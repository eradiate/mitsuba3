#pragma once

#include <mitsuba/core/ray.h>
#include <mitsuba/core/properties.h>
#include <mitsuba/render/bsdf.h>
#include <mitsuba/render/emitter.h>
#include <mitsuba/render/integrator.h>
#include <mitsuba/render/records.h>
#include <mitsuba/render/medium.h>
#include <mitsuba/render/phase.h>


NAMESPACE_BEGIN(mitsuba)

/**
 * \brief This list of flags is used to differentiate the type of paths that
 * are present in the stack.
 */
enum class PathTypeFlag : uint32_t {
    /// Default when standard path tracing with no variance reduction method.
    Standard    = 0x0000,

    /// NLE: natural path from which Clones are spawned.
    Mother      = 0x0001,

    /// NLE: path cloned from a mother path.
    Clone       = 0x0002,

    /// Path that underwent a splitting operation.
    Split       = 0x0004,

    /// Set of path types that constitute the NLE variance reduction method
    NLE         = Mother | Clone,
};
MI_DECLARE_ENUM_OPERATORS(PathTypeFlag)

/**
 * \brief EO volumetric path tracer, shared by the \c eovolpath and \c lidar
 * plugins. See \c eovolpath.cpp for the user documentation.
 *
 * The transport loop is implemented by \ref trace(), which hands each
 * contribution to a callback together with the length of the path that carries
 * it.
 */
template <typename Float, typename Spectrum>
class EOVolumetricPathIntegrator : public MonteCarloIntegrator<Float, Spectrum> {

public:
    MI_IMPORT_BASE(MonteCarloIntegrator, m_max_depth, m_rr_depth, m_hide_emitters)
    MI_IMPORT_TYPES(Scene, Sampler, Emitter, EmitterPtr, BSDF, BSDFPtr, Medium,
                    MediumPtr, PhaseFunction, PhaseFunctionContext)

private:

    struct PathState {
        Mask active;
        UInt32 depth;
        Ray3f ray;
        Spectrum throughput;
        MediumPtr medium;
        Float eta;
        Interaction3f last_scatter_event;
        Float last_scatter_direction_pdf;
        Mask specular_chain;
        Mask valid_ray;
        Float split_weight_rr;
        UInt32 path_flag;
        UInt32 local_depth;
        Float path_length;

        DRJIT_STRUCT(PathState, active, depth, ray, throughput, \
            medium, eta, last_scatter_event, last_scatter_direction_pdf, \
            specular_chain, valid_ray, split_weight_rr, \
            path_flag, local_depth, path_length)
    };

    static constexpr size_t LS_STACK_SIZE = 4;

    using PathStack = dr::Array<PathState, LS_STACK_SIZE>;
    using CountStack = dr::Array<UInt32, LS_STACK_SIZE>;

    struct LoopState {
        PathState current;
        Spectrum result;
        PathStack stack;
        CountStack counts;
        Int32 stack_counter;  // -1 means empty (no saved state)
        Sampler* sampler;
        Mask active;

        DRJIT_STRUCT(LoopState, current, result, stack, counts, stack_counter, sampler, active)
    };

public:

    EOVolumetricPathIntegrator(const Properties &props) : Base(props) {
        m_rr_factor = props.get<ScalarFloat>("rr_factor", 0.97f);

        if (m_rr_factor < 0.f || m_rr_factor > 1.f)
            Throw("`rr_factor` is outside range [0.,1.].");

        m_use_ddis = props.get<bool>("use_ddis", false);
        m_use_ddis_surface = props.get<bool>("use_ddis_surface", true);

        // Prediction Based Splitting (PBS) Properties
        m_use_pbs                   = props.get<bool>("use_pbs", false);
        m_pbs_max_split_count       = props.get<ScalarUInt32>("pbs_max_split_count", 50);
        m_pbs_min_split_threshold   = props.get<ScalarFloat>("pbs_min_split_threshold", 3.f);
        m_pbs_crit_rr_threshold     = props.get<ScalarFloat>("pbs_crit_rr_threshold", 0.33f);
        m_pbs_min_rr_threshold      = props.get<ScalarFloat>("pbs_min_rr_threshold", 0.2f);

        if (m_use_pbs && !m_use_ddis)
            Throw("`use_pbs=True` requires `use_ddis=True`");

        if (m_use_pbs && (m_pbs_crit_rr_threshold <  0.f || m_pbs_crit_rr_threshold >= 1.f))
            Throw("`pbs_crit_rr_threshold` must be between 0 and 1.");

        if (m_use_pbs && (m_pbs_min_rr_threshold <  0.f || m_pbs_min_rr_threshold >= 1.f))
            Throw("`pbs_min_rr_threshold` must be between 0 and 1.");

        if (m_use_pbs && (m_pbs_min_split_threshold < 1.f))
            Throw("`pbs_min_split_threshold` must be greater than 1.");

        // N-tuple Local Estimate (NLE) Properties
        m_use_nle                = props.get<bool>("use_nle", false);
        m_nle_first_clone_depth  = props.get<ScalarUInt32>("nle_first_clone_depth", 5);
        m_nle_max_clone_depth    = props.get<ScalarUInt32>("nle_max_clone_depth", 12);
        m_nle_nee_per_clone      = props.get<ScalarUInt32>("nle_nee_per_clone", 11);

        if (m_use_nle && !m_use_ddis)
            Throw("`use_nle=True` requires `use_ddis=True`");

        if (m_use_nle && (m_nle_max_clone_depth <= 1 || m_nle_nee_per_clone <= 1))
            Throw("`nle_max_clone_depth` and `nle_nee_per_clone` must be larger than one");

        if (m_use_nle && m_nle_max_clone_depth < m_nle_nee_per_clone )
            Throw("`nle_max_clone_depth` must be larger or equal to `nle_nee_per_clone`.");
    }

    // === Stack helpers ===

    void write(Int32 index, LoopState &ls, const PathState &ps,
               UInt32 count, Mask active = true) const {
        if constexpr (!dr::is_jit_v<Float>) {
            if (active) {
                ls.stack[index]  = ps;
                ls.counts[index] = count;
            }
        } else {
            for (size_t i = 0; i < LS_STACK_SIZE; ++i) {
                Mask cond = (Int32(i) == index) && active;
                dr::masked(ls.stack[i],  cond) = ps;
                dr::masked(ls.counts[i], cond) = count;
            }
        }
    }

    void update_current(Int32 index, LoopState &ls, Mask active = true) const {
        if constexpr (!dr::is_jit_v<Float>) {
            dr::masked(ls.current, active) = ls.stack[int(index)];
        } else {
            for (size_t i = 0; i < LS_STACK_SIZE; ++i)
                ls.current = dr::select((Int32(i) == index) && active, ls.stack[i], ls.current);
        }
    }

    // === Splitting interface ===

    /// Push ps onto the stack at stack_counter+1, or overwrite the top entry if
    /// its count is one. Returns the mask of lanes that successfully pushed
    /// (stack was not full).
    Mask push(LoopState &ls, const PathState &ps, UInt32 count, Mask active) const {
        Mask reuse = false;
        if constexpr (!dr::is_jit_v<Float>) {
            reuse = ls.stack_counter >= 0 && ls.counts[ls.stack_counter] == 1u;
        } else {
            for (size_t i = 0; i < LS_STACK_SIZE; ++i)
                reuse |= (Int32(i) == ls.stack_counter) && (ls.counts[i] == 1u);
        }
        Int32 index = dr::select(reuse, ls.stack_counter, ls.stack_counter + 1);
        Mask can_push = active && (index < Int32(LS_STACK_SIZE));
        write(index, ls, ps, count, can_push);
        dr::masked(ls.stack_counter, can_push) = index;
        return can_push;
    }

    /// Decrement count at the current top and pop if exhausted. Cascade through
    /// the stack if the count is equal to zero.
    /// Returns true for lanes whose stack is now empty (stack_counter < 0).
    Mask pop(LoopState &ls, Mask active) const {
        if constexpr (!dr::is_jit_v<Float>) {
            if (active) {
                for (int i = int(ls.stack_counter); i >= 0; --i) {
                    ls.counts[i]--;
                    if (ls.counts[i] > 0) break;
                    ls.stack_counter--;
                }
            }
        } else {
            for (int i = int(LS_STACK_SIZE) - 1; i >= 0; --i) {
                Mask is_top = active && (Int32(i) == ls.stack_counter);
                dr::masked(ls.counts[i], is_top) -= 1;
                dr::masked(ls.stack_counter, is_top && (ls.counts[i] == 0)) -= 1;
            }
        }
        return active && (ls.stack_counter < Int32(0));
    }

    void terminate_ray(LoopState &ls) const {
        Mask terminated = ls.active && !ls.current.active;
        Mask empty = pop(ls, terminated);
        ls.active &= !empty;

        // Clip to 0 so update_current never receives a -1 index (UB in debug).
        dr::masked(ls.stack_counter, empty) = Int32(0);

        // In scalar mode stack_counter may still be -1 for fully-drained stacks;
        // the clipping above handles it, but the early return is a cheap guard.
        if (dr::none_or<false>(ls.active))
            return;

        update_current(ls.stack_counter, ls, terminated && ls.active);
    }

    std::pair<Spectrum, Mask> sample(const Scene *scene,
                                     Sampler *sampler,
                                     const RayDifferential3f &ray_,
                                     const Medium *initial_medium,
                                     Float * /* aovs */,
                                     Mask active) const override {
        MI_MASKED_FUNCTION(ProfilerPhase::SamplingIntegratorSample, active);

        return trace(
            scene, sampler, ray_, initial_medium, dr::Infinity<ScalarFloat>, false,
            [](Spectrum &result, const Spectrum &value, const Float & /* length */,
               const UInt32 & /* order */, const Vector3f & /* d */, Mask active) {
                dr::masked(result, active) += value;
            },
            active);
    }

    /**
     * \brief Trace a path and report its contributions.
     *
     * \param max_path_length
     *     Paths that can no longer reach the emitter within this length are
     *     dropped. A finite value requires a single, position-delta emitter.
     *
     * \param full_mueller
     *     Replace the (unpolarized) emission by an identity Mueller matrix with
     *     the same intensity, so that contributions hold the Mueller matrix of
     *     the whole path. Only relevant in polarized variants.
     *
     * \param record
     *     Callable with signature <tt>(Spectrum &result, value, length, order,
     *     d, active)</tt>, where \c result is the returned accumulator, \c
     *     length is the total path length including the emitter connection, \c
     *     order is the scattering order and \c d points towards the emitter.
     */
    template <typename Record>
    std::pair<Spectrum, Mask> trace(const Scene *scene,
                                    Sampler *sampler,
                                    const Ray3f &ray_,
                                    const Medium *initial_medium,
                                    ScalarFloat max_path_length,
                                    bool full_mueller,
                                    const Record &record,
                                    Mask active) const {
        // If there is an environment emitter and emitters are visible: all rays will be valid
        // Otherwise, it will depend on whether a valid interaction is sampled
        Mask valid_ray = !m_hide_emitters && (scene->environment() != nullptr);

        // For now, don't use ray differentials
        Ray3f ray = ray_;

        // Tracks radiance scaling due to index of refraction changes
        Float eta(1.f);

        Spectrum throughput(1.f), result(0.f);
        MediumPtr medium = initial_medium;
        Mask specular_chain = active && !m_hide_emitters;
        UInt32 depth = 0, local_depth = 0;

        UInt32 channel = 0;
        if (is_rgb_v<Spectrum>) {
            uint32_t n_channels = (uint32_t) dr::size_v<Spectrum>;
            channel = (UInt32) dr::minimum(sampler->next_1d(active) * n_channels, n_channels - 1);
        }

        Interaction3f last_scatter_event = dr::zeros<Interaction3f>();
        Float last_scatter_direction_pdf = 1.f;

        // VROOM variables
        UInt32 path_flag =
            dr::select(m_use_nle, +PathTypeFlag::Mother, +PathTypeFlag::Standard);
        Float split_weight_rr = 1.f;

        /* Set up a Dr.Jit loop (optimizes away to a normal loop in scalar mode,
           generates wavefront or megakernel renderer based on configuration).
           Register everything that changes as part of the loop here */
        PathState ps = {
            active,
            depth,
            ray,
            throughput,
            medium,
            eta,
            last_scatter_event,
            last_scatter_direction_pdf,
            specular_chain,
            valid_ray,
            split_weight_rr,
            path_flag,
            local_depth,
            Float(0.f) /* path_length */
        };

        PathStack stack;
        CountStack counts;
        for (size_t i = 0; i < LS_STACK_SIZE; ++i) {
            stack[i]  = dr::zeros<PathState>();
            counts[i] = UInt32(0);
        }
        Int32 stack_counter = Int32(-1);

        LoopState ls {
            ps,
            result,
            stack,
            counts,
            stack_counter,
            sampler,
            active
        };

        // Base sentinel: push the initial path state with count 1 so that
        // pop() cascades through it and deactivates the lane when done.
        push(ls, ps, UInt32(1), active);

        dr::tie(ls) = dr::while_loop(dr::make_tuple(ls),
            [](const LoopState& ls) { return ls.active; }, // LoopState active flag
            [this, scene, channel, max_path_length, full_mueller, &record](LoopState& ls) {

            Mask& active = ls.current.active; // PathState active flag
            UInt32& depth = ls.current.depth;
            Ray3f& ray = ls.current.ray;
            Spectrum& throughput = ls.current.throughput;
            Spectrum& result = ls.result;
            MediumPtr& medium = ls.current.medium;
            Float& eta = ls.current.eta;
            Interaction3f& last_scatter_event = ls.current.last_scatter_event;
            Float& last_scatter_direction_pdf = ls.current.last_scatter_direction_pdf;
            Mask& specular_chain = ls.current.specular_chain;
            Mask& valid_ray = ls.current.valid_ray;
            Sampler* sampler = ls.sampler;
            Float& split_weight_rr = ls.current.split_weight_rr;
            UInt32& path_flag    = ls.current.path_flag;
            UInt32& local_depth  = ls.current.local_depth;
            Float& path_length   = ls.current.path_length;

            MediumInteraction3f mei = dr::zeros<MediumInteraction3f>();
            SurfaceInteraction3f si = dr::zeros<SurfaceInteraction3f>();

            Mask is_mother = has_flag(path_flag, PathTypeFlag::Mother);
            Mask is_clone = has_flag(path_flag, PathTypeFlag::Clone);

            // ----------------- Handle termination of paths ------------------
            active &= dr::any(unpolarized_spectrum(throughput) != 0.f);

            Float q = 1.f;
            Mask perform_rr = false;

            // Standard Russian roulette:
            // Try to keep path weights equal to one, while accounting for the
            // solid angle compression at refractive index boundaries. Stop with at least some
            // probability to avoid getting stuck (e.g. due to total internal reflection)
            dr::masked(q, !m_use_pbs) =
                dr::minimum(dr::max(unpolarized_spectrum(throughput)) * dr::square(eta), m_rr_factor);
            dr::masked(perform_rr, !m_use_pbs) =
                (depth > (uint32_t) m_rr_depth);

            // PBS Russian Roulette:
            // Eliminate path that are predicted to have a small contribution.
            // Mask do_pbs_rr = m_use_pbs && (is_clone || has_flag(path_flag, PathTypeFlag::Split));
            Mask do_pbs_rr = m_use_pbs; // always apply
            // Comparison to the current throughut to avoid values larger than one.
            dr::masked(q, do_pbs_rr) =
                dr::minimum(dr::maximum(dr::maximum(split_weight_rr, m_pbs_min_rr_threshold),
                                        dr::max(unpolarized_spectrum(throughput))),
                            1.f);
            dr::masked(perform_rr, do_pbs_rr) =
                (split_weight_rr < m_pbs_crit_rr_threshold);

            // apply russian roulette
            active &= sampler->next_1d(active) < q || !perform_rr;
            dr::masked(throughput, perform_rr) *= dr::rcp(dr::detach(q));

            active &= depth < (uint32_t) m_max_depth;
            if (dr::none_or<false>(active)) {
                terminate_ray(ls);
                return;
            }

            // ----------------------- Sampling the RTE -----------------------
            Mask active_medium  = active && (medium != nullptr);
            Mask active_surface = active && !active_medium;

            Mask act_null_scatter = false, act_medium_scatter = false,
                 escaped_medium = false;

            dr::masked(si, active) = scene->ray_intersect(ray, active);
            dr::masked(ray.maxt, active) = si.t;

            Float ddis_threshold = -1.f;
            split_weight_rr = dr::max(unpolarized_spectrum(throughput));
            UInt32 medium_component = 0;

            if (dr::any_or<true>(active_medium)) {
                Mask has_ddis_phase = medium->ddis_phase_function() != nullptr;

                dr::masked(ddis_threshold,
                    active_medium && m_use_ddis && has_ddis_phase) = medium->ddis_threshold();

                auto [ms, weight] = medium->sample_real_interaction(
                    ray, sampler->next_1d(active_medium), channel,
                    active_medium);

                dr::masked(throughput, active_medium) *= weight;
                dr::masked(mei, active_medium) = ms.mei;
                dr::masked(medium_component, active_medium) = ms.component;

                escaped_medium = active_medium && !mei.is_valid();
                active_medium &= mei.is_valid();

                act_medium_scatter = !escaped_medium && active_medium;
                dr::masked(depth, act_medium_scatter) += 1;
                dr::masked(local_depth, act_medium_scatter) += 1;
                dr::masked(last_scatter_event, act_medium_scatter) = mei;
            }

            dr::masked(path_length, active) +=
                dr::select(act_medium_scatter, mei.t, si.t);

            // Cleared when the path can no longer close within max_path_length
            Mask in_range = path_length <= max_path_length;

            // Dont estimate lighting if we exceeded number of bounces
            active &= depth < (uint32_t) m_max_depth;
            active &= !(has_flag(path_flag, PathTypeFlag::Clone)
                        && local_depth > (uint32_t)m_nle_max_clone_depth);
            act_medium_scatter &= active;
            if (dr::any_or<true>(act_medium_scatter)) {

                PhaseFunctionContext phase_ctx(sampler);
                auto ddis_phase = mei.medium->ddis_phase_function();
                auto [phase, phase_mei] = mei.medium->phase_function(
                    mei, medium_component, act_medium_scatter);

                // --------------------- NLE setup ---------------------
                Mask use_nle = act_medium_scatter && m_use_nle;

                // Clone creation: mother at/past nle_first_clone_depth, spaced by nle_nee_per_clone
                Mask create_clone = active && is_mother
                    && depth >= (uint32_t)m_nle_first_clone_depth
                    && ((depth - (uint32_t)m_nle_first_clone_depth) % (uint32_t)m_nle_nee_per_clone == 0);

                // --------------------- Emitter sampling ---------------------
                Mask sample_emitters = mei.medium->use_emitter_sampling();
                valid_ray |= act_medium_scatter;
                specular_chain &= !act_medium_scatter;
                specular_chain |= act_medium_scatter && !sample_emitters;

                Mask active_e = act_medium_scatter && sample_emitters;
                Mask perform_ddis = ddis_threshold > 0.f && active_e;
                Mask active_nee = active_e;

                if (dr::any_or<true>(use_nle)) {
                    // DDIS: restrict to create_clone or existing clone when NLE is on
                    dr::masked(perform_ddis, use_nle) &=
                        (depth <= (uint32_t)m_nle_first_clone_depth) || (create_clone || is_clone);

                    // NEE gating:
                    //  Mother: before nle_first_clone_depth only
                    //  First clone (creation_depth == nle_first_clone_depth): always NEE
                    //  Subsequent clones: last nle_nee_per_clone scatters only
                    // local_depth is already incremented → 1-indexed at NEE time
                    dr::masked(active_nee, use_nle) &=
                        (depth <= (uint32_t)m_nle_first_clone_depth)
                        || (is_clone
                        && ( (depth - local_depth) == (uint32_t) m_nle_first_clone_depth
                           || local_depth > (uint32_t) (m_nle_max_clone_depth - m_nle_nee_per_clone)));
                }

                MediumInteraction3f ddis_mei = mei;

                if (dr::any_or<true>(active_e)) {
                    // Externalize direction sampling so ds.d is available for DDIS setup
                    auto [ds, emitter_val] = scene->sample_emitter_direction(
                        mei, sampler->next_2d(active_e), false, active_e);
                    dr::masked(emitter_val, ds.pdf == 0.f) = 0.f;
                    if constexpr (is_polarized_v<Spectrum>) {
                        if (full_mueller)
                            emitter_val = Spectrum(unpolarized_spectrum(emitter_val));
                    }
                    Float total_length = path_length + ds.dist;
                    dr::masked(in_range, active_e) &= total_length <= max_path_length;

                    if (dr::any_or<true>(perform_ddis)) {
                        // DDIS incoming direction towards emitter
                        dr::masked(ddis_mei.wi,       perform_ddis) = -ds.d;
                        dr::masked(ddis_mei.sh_frame, perform_ddis) = Frame3f(-ds.d);
                    }

                    if (dr::any_or<true>(active_nee)) {

                        auto [phase_val, phase_pdf] = phase->eval_pdf(
                            phase_ctx, phase_mei, ds.d, active_nee);

                        // With DDIS, we make the assumption that the illumination is collimated
                        // and thus direction pdf is 0. in the MIS weight.

                        auto [emitted, ds_out] = sample_emitter(
                            ds, emitter_val, mei, scene, sampler, medium, channel, active_nee);
                        Spectrum contrib = throughput * phase_val * emitted *
                            mis_weight(ds.pdf, dr::select(ds.delta, 0.f, phase_pdf));
                        record(result, contrib, total_length, depth, ds.d, active_nee);
                    }
                }

                // ------------------ Phase function sampling -----------------
                auto [wo, phase_weight, phase_pdf] = phase->sample(
                        phase_ctx, phase_mei,
                        sampler->next_1d(act_medium_scatter),
                        sampler->next_2d(act_medium_scatter),
                        act_medium_scatter);

                // --------------------- NLE clone creation --------------------
                if (dr::any_or<true>(create_clone)) {
                    PathState mps = ls.current;
                    mps.ray                         = mei.spawn_ray(wo);
                    mps.throughput                  *= phase_weight;
                    mps.last_scatter_direction_pdf  = phase_pdf;
                    // Requires a count of two to account for the continuing clone.
                    push(ls, mps, UInt32(2), create_clone);

                    dr::masked(path_flag,   create_clone) = +PathTypeFlag::Clone;
                    dr::masked(local_depth, create_clone) = UInt32(0);

                    is_mother = !create_clone;
                    is_clone = create_clone;
                }

                // ------------------------ DDIS -------------------------------
                if (dr::any_or<true>(perform_ddis)) {
                    Spectrum natural_val = phase_weight * phase_pdf;
                    Float natural_pdf = phase_pdf;

                    Float eps = sampler->next_1d(active_medium);
                    Mask active_ddis = (eps < ddis_threshold) && act_medium_scatter && perform_ddis;

                    if(dr::any_or<true>(active_ddis)) {
                        auto [ddis_wo, ddis_weight, ddis_pdf] =
                            ddis_phase->sample(phase_ctx, ddis_mei,
                            sampler->next_1d(active_ddis),
                            sampler->next_2d(active_ddis),
                            active_ddis);

                        dr::masked(wo, active_ddis) = ddis_wo;

                        auto [new_natural_val, new_natural_pdf] =
                            phase->eval_pdf(phase_ctx, phase_mei, wo,
                                            active_ddis);
                        dr::masked(natural_val, active_ddis) = new_natural_val;
                        dr::masked(natural_pdf, active_ddis) = new_natural_pdf;
                    }

                    auto [ddis_val, ddis_pdf] =
                        ddis_phase->eval_pdf(phase_ctx, ddis_mei, wo, perform_ddis);

                    dr::masked(phase_pdf, perform_ddis) =
                        ((1.f - ddis_threshold) * natural_pdf + ddis_threshold * ddis_pdf);
                    dr::masked(phase_weight, perform_ddis) = natural_val / phase_pdf;

                    // split_weight computed for all perform_ddis lanes; use_pbs gates PBS below
                    dr::masked(split_weight_rr, perform_ddis) =
                        dr::max(unpolarized_spectrum(ddis_val * throughput));
                    dr::masked(split_weight_rr, perform_ddis) *=
                        dr::select(depth <= 7, 1.5f, 1.f+0.1/Float(depth));
                }

                act_medium_scatter &= phase_pdf > 0.f;

                // ----------------------- Update Path -------------------------

                Ray3f new_ray  = mei.spawn_ray(wo);
                dr::masked(ray, act_medium_scatter) = new_ray;
                dr::masked(last_scatter_direction_pdf, act_medium_scatter) = phase_pdf;
                dr::masked(throughput, act_medium_scatter) *= phase_weight;
            }

            // --------------------- Surface Interactions ---------------------
            // Interact with the surface only if we haven't interacted with the
            // medium before and there is a valid intersection (already accounted).
            active_surface |= escaped_medium;

            if (dr::any_or<true>(active_surface)) {
                // ---------------------- Hide area emitters ----------------------
                if (m_hide_emitters && dr::any_or<true>(depth == 0u)) {
                    // Are we on the first segment and did we hit an area emitter?
                    // If so, skip all area emitters along this ray
                    Mask skip_emitters = si.is_valid() &&
                                         (si.shape->emitter() != nullptr) &&
                                         (depth == 0);

                    if (dr::any_or<true>(skip_emitters)) {
                        Ray3f ray = si.spawn_ray(ray.d);
                        PreliminaryIntersection3f pi =
                            Base::skip_area_emitters(scene, ray, true, skip_emitters);
                        SurfaceInteraction3f si_after_skip =
                            pi.compute_surface_interaction(ray, +RayFlags::All, skip_emitters);
                        dr::masked(si, skip_emitters) = si_after_skip;
                    }
                }

                // ---------------- Intersection with emitters ----------------
                Mask ray_from_camera = active_surface && (depth == 0u);
                Mask count_direct = ray_from_camera || specular_chain;
                EmitterPtr emitter = si.emitter(scene);
                Mask active_e = active_surface && (emitter != nullptr) &&
                                !((depth == 0u) && m_hide_emitters);

                if (dr::any_or<true>(active_e)) {
                    Float emitter_pdf = 1.0f;
                    if (dr::any_or<true>(active_e && !count_direct)) {
                        // Get the PDF of sampling this emitter using next event estimation
                        DirectionSample3f ds(scene, si, last_scatter_event);
                        emitter_pdf = scene->pdf_emitter_direction(last_scatter_event, ds, active_e);
                    }
                    Spectrum emitted = emitter->eval(si, active_e);
                    Spectrum contrib = dr::select(count_direct, throughput * emitted,
                                                  throughput * mis_weight(last_scatter_direction_pdf, emitter_pdf) * emitted);
                    record(result, contrib, path_length, depth, ray.d, active_e);
                }
            }
            active_surface &= si.is_valid();
            active &= !(has_flag(path_flag, PathTypeFlag::Clone)
                        && (local_depth + 1)> (uint32_t)m_nle_max_clone_depth);
            active_surface &= active;

            if (dr::any_or<true>(active_surface)) {

                // --------------------- NLE setup (surface) ---------------------
                Mask use_nle = active_surface && m_use_nle;


                // Tentative clone creation (non_null_bsdf not yet known)
                Mask create_clone = use_nle
                    && is_mother
                    && (depth + 1) >= (uint32_t)m_nle_first_clone_depth
                    && ((depth + 1 - (uint32_t)m_nle_first_clone_depth) % (uint32_t)m_nle_nee_per_clone == 0);

                // --------------------- Emitter sampling ---------------------
                BSDFContext ctx;
                BSDFPtr bsdf  = si.bsdf(ray);

                Mask active_e = active_surface && has_flag(bsdf->flags(), BSDFFlags::Smooth) && (depth + 1 < (uint32_t) m_max_depth);
                Mask perform_ddis = m_use_ddis_surface
                                    && (medium != nullptr)
                                    && (ddis_threshold > 0.f)
                                    && !has_flag(bsdf->flags(), BSDFFlags::Delta)
                                    && !has_flag(bsdf->flags(), BSDFFlags::Null)
                                    && active_e;
                Mask active_nee = active_e;

                if (dr::any_or<true>(use_nle)) {
                    dr::masked(perform_ddis, use_nle) &=
                        ((depth+1) <= (uint32_t)m_nle_first_clone_depth) || (create_clone || is_clone);

                    dr::masked(active_nee, use_nle) &=
                        ((depth + 1) <= (uint32_t)m_nle_first_clone_depth)
                        || (is_clone
                            && ( (depth - local_depth) == (uint32_t) m_nle_first_clone_depth
                            || (local_depth + 1) > (uint32_t) (m_nle_max_clone_depth - m_nle_nee_per_clone)));
                }

                MediumInteraction3f ddis_mei = dr::zeros<MediumInteraction3f>();
                ddis_mei.p = si.p;
                ddis_mei.time = si.time;
                ddis_mei.wavelengths = si.wavelengths;
                ddis_mei.medium = medium;
                PhaseFunctionContext phase_ctx(sampler);

                if (likely(dr::any_or<true>(active_e))) {
                    auto [ds, emitter_val] = scene->sample_emitter_direction(
                        si, sampler->next_2d(active_e), false, active_e);
                    dr::masked(emitter_val, ds.pdf == 0.f) = 0.f;
                    if constexpr (is_polarized_v<Spectrum>) {
                        if (full_mueller)
                            emitter_val = Spectrum(unpolarized_spectrum(emitter_val));
                    }
                    Float total_length = path_length + ds.dist;
                    dr::masked(in_range, active_e) &= total_length <= max_path_length;

                    if (dr::any_or<true>(perform_ddis)) {
                        // Set ddis incoming direction towards emitter
                        dr::masked(ddis_mei.wi, perform_ddis) = -ds.d;
                        dr::masked(ddis_mei.sh_frame, perform_ddis) = Frame3f(-ds.d);
                    }

                    // Query the BSDF for that emitter-sampled direction
                    Vector3f wo       = si.to_local(ds.d);
                    Spectrum bsdf_val = bsdf->eval(ctx, si, wo, active_e);
                    bsdf_val = si.to_world_mueller(bsdf_val, -wo, si.wi);

                    // Determine probability of having sampled that same
                    // direction using BSDF sampling.
                    Float bsdf_pdf = bsdf->pdf(ctx, si, wo, active_e);

                    if (dr::any_or<true>(active_nee)) {
                        auto [emitted, ds_out] = sample_emitter(
                            ds, emitter_val, si, scene, sampler, medium, channel, active_nee);
                        Spectrum contrib = throughput * bsdf_val *
                            mis_weight(ds.pdf, dr::select(ds.delta, 0.f, bsdf_pdf)) * emitted;
                        record(result, contrib, total_length, depth + 1, ds.d, active_nee);
                    }
                }

                // ----------------------- BSDF sampling ----------------------
                auto [bs, bsdf_val] = bsdf->sample(ctx, si, sampler->next_1d(active_surface),
                                                   sampler->next_2d(active_surface), active_surface);

                Mask non_null_bsdf = active_surface && !has_flag(bs.sampled_type, BSDFFlags::Null);

                // Finalize clone creation condition
                create_clone &= non_null_bsdf;

                // --------------------- NLE clone creation --------------------
                if (dr::any_or<true>(create_clone)) {
                    Spectrum bsdf_val_world =
                        si.to_world_mueller(bsdf_val, -bs.wo, si.wi);

                    PathState mps = ls.current;
                    mps.ray                         = si.spawn_ray(si.to_world(bs.wo));
                    mps.throughput                  *= bsdf_val_world;
                    mps.eta                         *= bs.eta;
                    mps.last_scatter_direction_pdf  = bs.pdf;

                    // create_clone already ensures that this is a non Null BSDF
                    mps.depth               += 1;
                    mps.last_scatter_event  = si;
                    mps.valid_ray           = true;

                    mps.specular_chain = specular_chain || has_flag(bs.sampled_type, BSDFFlags::Delta);
                    mps.specular_chain &= !(active_surface && has_flag(bs.sampled_type, BSDFFlags::Smooth));

                    Mask has_medium_trans = create_clone && active_surface && si.is_medium_transition();
                    dr::masked(mps.medium, has_medium_trans) = si.target_medium(si.spawn_ray(si.to_world(bs.wo)).d);

                    push(ls, mps, UInt32(2), create_clone);

                    dr::masked(path_flag,      create_clone) = (uint32_t)PathTypeFlag::Clone;
                    dr::masked(local_depth,    create_clone) = UInt32(0);

                    is_mother = !create_clone;
                    is_clone = create_clone;
                }

                // ------------------------- DDIS ------------------------------
                if (dr::any_or<true>(perform_ddis)) {

                    auto ddis_phase = medium->ddis_phase_function();
                    Spectrum natural_val = bsdf_val * bs.pdf;
                    Float natural_pdf = bs.pdf;

                    Float eps = sampler->next_1d(perform_ddis);
                    Mask active_ddis = (eps < ddis_threshold) && perform_ddis;

                    // Sample from the ddis phase function
                    if (dr::any_or<true>(active_ddis)) {
                        auto [wo, phase_weight, phase_pdf] =
                            ddis_phase->sample(phase_ctx, ddis_mei,
                                sampler->next_1d(active_ddis),
                                sampler->next_2d(active_ddis),
                                active_ddis);

                        dr::masked(bs.wo, active_ddis)  = si.to_local(wo);
                        dr::masked(bs.eta, active_ddis) = 1.f;

                        auto [new_natural_val, new_natural_pdf] =
                            bsdf->eval_pdf(ctx, si, bs.wo, active_ddis);
                        dr::masked(natural_val, active_ddis) = new_natural_val;
                        dr::masked(natural_pdf, active_ddis) = new_natural_pdf;
                    }

                    auto [ddis_val, ddis_pdf] =
                        ddis_phase->eval_pdf(phase_ctx, ddis_mei,
                                                      si.to_world(bs.wo),
                                                      perform_ddis);

                    dr::masked(bs.pdf, perform_ddis) =
                        ((1.f - ddis_threshold) * natural_pdf + ddis_threshold * ddis_pdf);
                    dr::masked(bsdf_val, perform_ddis) = natural_val / bs.pdf;

                    dr::masked(split_weight_rr, perform_ddis) =
                        dr::max(unpolarized_spectrum(ddis_val * throughput));
                    dr::masked(split_weight_rr, perform_ddis) *=
                        dr::select(depth <= 7, 1.5f, 1.f+0.1/Float(depth));
                }

                bsdf_val = si.to_world_mueller(bsdf_val, -bs.wo, si.wi);

                dr::masked(throughput, active_surface) *= bsdf_val;
                dr::masked(eta, active_surface) *= bs.eta;

                Ray3f bsdf_ray                  = si.spawn_ray(si.to_world(bs.wo));
                dr::masked(ray, active_surface) = bsdf_ray;

                dr::masked(depth, non_null_bsdf) += 1;
                // skip surface creation event to start at local depth 0
                dr::masked(local_depth, non_null_bsdf && !create_clone) += 1;

                // update the last scatter PDF event if we encountered a non-null scatter event
                dr::masked(last_scatter_event, non_null_bsdf) = si;
                dr::masked(last_scatter_direction_pdf, non_null_bsdf) = bs.pdf;

                valid_ray |= non_null_bsdf;
                specular_chain |= non_null_bsdf && has_flag(bs.sampled_type, BSDFFlags::Delta);
                specular_chain &= !(active_surface && has_flag(bs.sampled_type, BSDFFlags::Smooth));
                act_null_scatter |= active_surface && has_flag(bs.sampled_type, BSDFFlags::Null);
                Mask has_medium_trans                = active_surface && si.is_medium_transition();
                dr::masked(medium, has_medium_trans) = si.target_medium(ray.d);
            }

            // --------------- Prediction Based Splitting ------------------
            Mask use_pbs = (active_surface || active_medium) && m_use_pbs
                              && ((is_mother && depth < m_nle_first_clone_depth) || !is_mother);
            Mask split = use_pbs && in_range && split_weight_rr > m_pbs_min_split_threshold;
            // Under NLE, mother paths keep one free slot for clone path push.
            split &= ls.stack_counter < dr::select(m_use_nle && is_mother,
                                                   Int32(LS_STACK_SIZE) - 2,
                                                   Int32(LS_STACK_SIZE) - 1);

            if (dr::any_or<true>(split)) {
                UInt32 split_count = dr::minimum(m_pbs_max_split_count, UInt32(split_weight_rr));
                dr::masked(throughput, split) /= Float(split_count);
                dr::masked(path_flag, split) |= +PathTypeFlag::Split;
                push(ls, ls.current, split_count, split);
            }

            active &= (active_surface | active_medium) && in_range;
            if (dr::any_or<true>(!active)) {
                terminate_ray(ls);
            }
        },
        "Volpath integrator");

        return { ls.result, ls.current.valid_ray };
    }

    /// Inner overload: ds and emitter_val pre-sampled; does shadow/transmittance traversal only.
    template <typename Interaction>
    std::tuple<Spectrum, DirectionSample3f>
    sample_emitter(DirectionSample3f ds, Spectrum emitter_val,
                   const Interaction &ref_interaction, const Scene *scene,
                   Sampler *sampler, MediumPtr medium,
                   UInt32 channel, Mask active) const {
        Spectrum transmittance(1.0f);

        dr::masked(emitter_val, ds.pdf == 0.f) = 0.f;
        active &= (ds.pdf != 0.f);

        if (dr::none_or<false>(active)) {
            return { emitter_val, ds };
        }

        Ray3f ray = ref_interaction.spawn_ray_to(ds.p);
        Float max_dist = ray.maxt;

        // Potentially escaping the medium if this is the current medium's boundary
        if constexpr (std::is_convertible_v<Interaction, SurfaceInteraction3f>)
            dr::masked(medium, ref_interaction.is_medium_transition()) =
                ref_interaction.target_medium(ray.d);

        Float total_dist = 0.f;
        SurfaceInteraction3f si = dr::zeros<SurfaceInteraction3f>();
        DirectionSample3f dir_sample = ds;

        struct LoopState {
            Mask active;
            Ray3f ray;
            Float total_dist;
            MediumPtr medium;
            SurfaceInteraction3f si;
            Spectrum transmittance;
            Sampler* sampler;

            DRJIT_STRUCT(LoopState, active, ray, total_dist, \
                medium, si, transmittance, sampler)
        } ls = {
            active,
            ray,
            total_dist,
            medium,
            si,
            transmittance,
            sampler
        };

        dr::tie(ls) = dr::while_loop(dr::make_tuple(ls),
            [](const LoopState& ls) { return dr::detach(ls.active); },
            [scene, channel, max_dist](LoopState& ls) {

            Mask& active = ls.active;
            Ray3f& ray = ls.ray;
            Float& total_dist = ls.total_dist;
            MediumPtr& medium = ls.medium;
            SurfaceInteraction3f& si = ls.si;
            Spectrum& transmittance = ls.transmittance;
            Sampler* sampler = ls.sampler;

            Float remaining_dist = max_dist - total_dist;
            ray.maxt = remaining_dist;
            active &= remaining_dist > 0.f;
            if (dr::none_or<false>(active))
                return;

            Mask active_medium  = active && (medium != nullptr);

            dr::masked(si, active) = scene->ray_intersect(ray, active);
            dr::masked(ray.maxt, active) = dr::minimum(si.t, remaining_dist);
            dr::masked(total_dist, active) += ray.maxt;

            if (dr::any_or<true>(active_medium)) {
                UnpolarizedSpectrum tr = medium->sample_transmittance(
                    ray, sampler->next_1d(active_medium), channel,
                    active_medium);

                dr::masked(transmittance, active_medium) *= tr;
            }

            // Handle interactions with surfaces
            Mask active_surface = si.is_valid() && active;
            if (dr::any_or<true>(active_surface)) {
                auto bsdf         = si.bsdf(ray);
                Spectrum bsdf_val = bsdf->eval_null_transmission(si, active_surface);
                bsdf_val = si.to_world_mueller(bsdf_val, si.wi, si.wi);
                dr::masked(transmittance, active_surface) *= bsdf_val;
            }

            // Update the ray with new origin & t parameter
            dr::masked(ray, active_surface) = si.spawn_ray(ray.d);
            ray.maxt = remaining_dist;

            // Continue tracing through scene if non-zero weights exist
            active &= active_surface &&
                      dr::any(unpolarized_spectrum(transmittance) != 0.f);

            // If a medium transition is taking place: Update the medium pointer
            Mask has_medium_trans = active_surface && si.is_medium_transition();
            if (dr::any_or<true>(has_medium_trans)) {
                dr::masked(medium, has_medium_trans) = si.target_medium(ray.d);
            }
        },
        "Volpath integrator emitter sampling with Extremum traversal & RRT.");

        return { ls.transmittance * emitter_val, dir_sample };
    }

    /// Outer overload: samples the emitter direction then calls the inner overload.
    template <typename Interaction>
    std::tuple<Spectrum, DirectionSample3f>
    sample_emitter(const Interaction &ref_interaction, const Scene *scene,
                   Sampler *sampler, MediumPtr medium,
                   UInt32 channel, Mask active) const {
        Spectrum transmittance(1.0f);

        auto [ds, emitter_val] = scene->sample_emitter_direction(ref_interaction, sampler->next_2d(active), false, active);
        return sample_emitter(ds, emitter_val, ref_interaction, scene, sampler, medium, channel, active);
    }


    //! @}
    // =============================================================

    std::string to_string() const override {
        std::ostringstream oss;
        oss << std::boolalpha
            << "EOVolumetricPathIntegrator[" << std::endl
            << "  max_depth = " << m_max_depth << "," << std::endl
            << "  rr_depth = " << m_rr_depth << "," << std::endl
            << "  rr_factor = " << m_rr_factor << "," << std::endl
            << "  hide_emitters = " << m_hide_emitters << "," << std::endl
            << "  use_ddis = " << m_use_ddis << "," << std::endl;
        if (m_use_ddis)
            oss << "  use_ddis_surface = " << m_use_ddis_surface << "," << std::endl;
        oss << "  use_pbs = " << m_use_pbs << "," << std::endl;
        if (m_use_pbs)
            oss << "  pbs_max_split_count = " << m_pbs_max_split_count << "," << std::endl
                << "  pbs_min_split_threshold = " << m_pbs_min_split_threshold << "," << std::endl
                << "  pbs_crit_rr_threshold = " << m_pbs_crit_rr_threshold << "," << std::endl
                << "  pbs_min_rr_threshold = " << m_pbs_min_rr_threshold << "," << std::endl;
        oss << "  use_nle = " << m_use_nle;
        if (m_use_nle)
            oss << "," << std::endl
                << "  nle_first_clone_depth = " << m_nle_first_clone_depth << "," << std::endl
                << "  nle_max_clone_depth = " << m_nle_max_clone_depth << "," << std::endl
                << "  nle_nee_per_clone = " << m_nle_nee_per_clone;
        oss << std::endl << "]";
        return oss.str();
    }

    Float mis_weight(Float pdf_a, Float pdf_b) const {
        pdf_a *= pdf_a;
        pdf_b *= pdf_b;
        Float w = pdf_a / (pdf_a + pdf_b);
        return dr::select(dr::isfinite(w), w, 0.f);
    };

    MI_DECLARE_CLASS(EOVolumetricPathIntegrator)

private:
    ScalarFloat m_rr_factor;

    bool m_use_ddis;
    bool m_use_ddis_surface;

    bool m_use_pbs;
    ScalarUInt32 m_pbs_max_split_count;
    ScalarFloat m_pbs_min_split_threshold;
    ScalarFloat m_pbs_crit_rr_threshold;
    ScalarFloat m_pbs_min_rr_threshold;

    bool m_use_nle;
    ScalarUInt32 m_nle_first_clone_depth;
    ScalarUInt32 m_nle_max_clone_depth;
    ScalarUInt32 m_nle_nee_per_clone;
};

NAMESPACE_END(mitsuba)
