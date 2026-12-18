#include <mitsuba/core/progress.h>
#include <mitsuba/render/eradiate/beams.h>
#include <mitsuba/render/eradiate/eovolpath.h>
#include <mitsuba/render/film.h>
#include <mitsuba/render/imageblock.h>
#include <mitsuba/render/mueller.h>
#include <mitsuba/render/sensor.h>

#include <nanothread/nanothread.h>

#include <mutex>

NAMESPACE_BEGIN(mitsuba)

/**!

.. _integrator-lidar:

LiDAR integrator (:monosp:`lidar`)
----------------------------------

.. pluginparameters::

 * - use_stokes
   - |bool|
   - Record the full Stokes vector instead of the intensity only. Requires a
     polarized variant. (Default: |false|)

 * - (other parameters)
   -
   - See :ref:`eovolpath <integrator-eovolpath>`.

This integrator computes the range-resolved signal recorded by a LiDAR. Light
paths are traced in reverse: the sensor, usually a
:ref:`laserbeam <sensor-laserbeam>`, is the *laser*; the only emitter of the
scene, usually a :ref:`lidarreceiver <emitter-lidarreceiver>`, is the
*receiver*. By reciprocity, emitter sampling is then the local estimate of the light collected
by the receiver, and all variance reduction methods of
:ref:`eovolpath <integrator-eovolpath>` apply.

The result is the fraction of the pulse energy collected in each range gate. The
range is half the length of the path from the laser to the receiver.

Film columns are range gates evenly covering the interval defined by the
``shutter_open`` and ``shutter_close`` parameters of the sensor, expressed as
ranges in scene units. Film rows are statistically independent batches, each
made of ``2 * n`` consecutive rows: ``n`` rows for single scattering, then ``n``
rows for multiple scattering, where ``n`` is 4 (I, Q, U, V) when ``use_stokes``
is set and 1 otherwise. Each batch is an estimate of the signal; the sample
count is split evenly across batches.

The sensor and the receiver can define several pulses with their ``to_worlds``
parameter. Each pulse then has its own group of batches, in order. All pulses
and batches are processed in parallel, and the sample count is that of a pulse.

Stokes vectors are relative to the up (+Y) axis of the sensor.

.. note:: This integrator is only available in scalar variants.
*/
template <typename Float, typename Spectrum>
class LidarIntegrator final
    : public EOVolumetricPathIntegrator<Float, Spectrum> {
public:
    MI_IMPORT_BASE(EOVolumetricPathIntegrator, trace, should_stop, m_stop,
                   m_render_timer)
    MI_IMPORT_TYPES(Scene, Sensor, Sampler, Film, ImageBlock, Emitter)

    LidarIntegrator(const Properties &props) : Base(props) {
        m_use_stokes = props.get<bool>("use_stokes", false);
        if (m_use_stokes && !is_polarized_v<Spectrum>)
            Throw("'use_stokes' requires a polarized variant.");
    }

    TensorXf render(Scene *scene, Sensor *sensor, UInt32 seed, uint32_t spp,
                    bool develop, bool /* evaluate */) override {
        // shortcut: scalar only, extend to JIT if Eradiate gains a JIT mode
        if constexpr (dr::is_jit_v<Float>) {
            DRJIT_MARK_USED(scene);
            DRJIT_MARK_USED(sensor);
            DRJIT_MARK_USED(seed);
            DRJIT_MARK_USED(spp);
            DRJIT_MARK_USED(develop);
            Throw("The 'lidar' integrator only supports scalar variants.");
        } else {
            ScopedPhase sp(ProfilerPhase::Render);
            m_stop = false;

            Film *film         = sensor->film();
            ScalarVector2u size = film->crop_size();
            ScalarPoint2i offset = film->crop_offset();
            uint32_t n_stokes = m_use_stokes ? 4 : 1,
                     n_rows   = 2 * n_stokes;
            ScalarFloat gate_open = sensor->shutter_open(),
                        gate_time = sensor->shutter_open_time();

            const LidarBeams<Float> *beams = find_lidar_beams<Float>(sensor);
            uint32_t n_pulses = beams ? (uint32_t) beams->size() : 1;
            if (size.y() % (n_pulses * n_rows) != 0)
                Throw("The film height must be a multiple of %u.",
                      n_pulses * n_rows);
            // Batches per pulse, then in total
            uint32_t n_batches = size.y() / (n_pulses * n_rows),
                     n_tasks   = n_batches * n_pulses;
            if (!(gate_time > 0.f))
                Throw("The shutter interval must not be empty.");
            if (!film->rfilter()->is_box_filter())
                Throw("This integrator requires a box reconstruction filter.");
            if (scene->emitters().size() != 1 ||
                !has_flag(scene->emitters()[0]->flags(),
                          EmitterFlags::DeltaPosition))
                Throw("This integrator requires a single emitter (the "
                      "receiver), with a point-like position.");
            const LidarBeams<Float> *receivers =
                find_lidar_beams<Float>(scene->emitters()[0].get());
            if ((receivers ? receivers->size() : 1) != n_pulses)
                Throw("The laser and the receiver must have the same number of "
                      "pulses.");

            Sampler *root_sampler = sensor->sampler();
            if (spp == 0)
                spp = root_sampler->sample_count();
            uint32_t batch_spp = (spp + n_batches - 1) / n_batches;
            {
                // Account for rounding done by the sampler
                ref<Sampler> sampler = root_sampler->fork();
                sampler->set_sample_count(batch_spp);
                batch_spp = sampler->sample_count();
            }

            film->prepare({});
            m_render_timer.reset();

            std::mutex mutex;
            uint32_t tasks_done = 0;
            ref<ProgressReporter> progress;
            Logger *logger = mitsuba::logger();
            if (logger && Info >= logger->log_level())
                progress = new ProgressReporter("Rendering");

            // Avoid overlaps in RNG seeding when a seed is manually specified
            seed *= n_tasks;

            dr::parallel_for(
                dr::blocked_range<uint32_t>(0, n_tasks, 1),
                [&](const dr::blocked_range<uint32_t> &range) {
                    for (uint32_t b = range.begin(); b != range.end(); ++b) {
                        uint32_t pulse = b / n_batches;
                        Vector3f up = beams
                            ? beams->beam((Float) pulse).y
                            : sensor->world_transform() * Vector3f(0.f, 1.f, 0.f);

                        ref<Sampler> sampler = root_sampler->fork();
                        sampler->set_sample_count(batch_spp);
                        sampler->seed(seed + b);

                        ref<ImageBlock> block = film->create_block(
                            ScalarVector2u(size.x(), n_rows),
                            false /* normalize */, false /* border */);
                        block->set_offset(offset +
                                          ScalarPoint2i(0, b * n_rows));
                        block->set_warn_negative(false); // Q, U, V are signed
                        block->clear();

                        uint32_t count = 0;
                        for (; count < batch_spp && !should_stop(); ++count) {
                            sample_pulse(scene, sensor, sampler, block,
                                         (Float) pulse, up, gate_open, gate_time,
                                         n_stokes);
                            sampler->advance();
                        }

                        if (count > 0)
                            block->tensor().array() *= dr::rcp((Float) count);
                        film->put_block(block);

                        if (progress) {
                            std::lock_guard<std::mutex> lock(mutex);
                            progress->update(++tasks_done /
                                             (float) n_tasks);
                        }
                    }
                });

            TensorXf result;
            if (develop)
                result = film->develop();
            return result;
        }
    }

    std::string to_string() const override {
        std::ostringstream oss;
        oss << "LidarIntegrator[" << std::endl
            << "  use_stokes = " << m_use_stokes << "," << std::endl
            << "  transport = " << string::indent(Base::to_string()) << std::endl
            << "]";
        return oss.str();
    }

    MI_DECLARE_CLASS(LidarIntegrator)

private:
    /// Trace one path from the laser and splat its contributions.
    void sample_pulse(const Scene *scene, const Sensor *sensor,
                      Sampler *sampler, ImageBlock *block, Float time,
                      const Vector3f &up,
                      ScalarFloat gate_open, ScalarFloat gate_time,
                      uint32_t n_stokes) const {
        Float wavelength_sample = 0.f;
        if constexpr (is_spectral_v<Spectrum>)
            wavelength_sample = sampler->next_1d();
        Point2f aperture_sample(.5f);
        if (sensor->needs_aperture_sample())
            aperture_sample = sampler->next_2d();

        auto [ray, ray_weight_] = sensor->sample_ray(
            time, wavelength_sample, Point2f(.5f), aperture_sample);
        const Spectrum &ray_weight = ray_weight_;
        const Wavelength &wavelengths = ray.wavelengths;

        ScalarFloat inv_gate = block->size().x() / gate_time;

        auto record = [&](Spectrum & /* result */, const Spectrum &value,
                          const Float &length, const UInt32 &order,
                          const Vector3f &d, Mask active) {
            Float gate = (.5f * length - gate_open) * inv_gate;
            if (!active || !(gate >= 0.f && gate < (Float) block->size().x()))
                return;

            Point2f pos(gate + block->offset().x(),
                        block->offset().y() + (order > 1 ? n_stokes : 0) + .5f);

            UnpolarizedSpectrum stokes[4];
            if constexpr (is_polarized_v<Spectrum>)
                received_stokes(ray_weight * value, d, up, stokes);
            else
                stokes[0] = ray_weight * value;

            for (uint32_t i = 0; i < n_stokes; ++i) {
                // Like in particle tracers, the weight channel is unused
                block->put(pos, wavelengths, Spectrum(stokes[i]), 1.f, 0.f);
                pos.y() += 1.f;
            }
        };

        trace(scene, sampler, ray, sensor->medium(),
              2.f * (gate_open + gate_time), true, record, true);
    }

    /**
     * \brief Stokes vector reaching the receiver, relative to \c up.
     *
     * \c value is the Mueller matrix \c M of the reversed path, from the
     * receiver to the laser, multiplied by the laser's analyzer matrix. The
     * matrix of the physical path is <tt>P * transpose(M) * P</tt>, with
     * <tt>P = diag(1, 1, -1, 1)</tt>. The sensor includes the rightmost \c P in
     * the analyzer, so that only the first row of \c value is needed.
     */
    static void received_stokes(const Spectrum &value, const Vector3f &d,
                                const Vector3f &up,
                                UnpolarizedSpectrum *result) {
        Vector3f basis = dr::normalize(up - d * dr::dot(up, d));
        auto R = mueller::rotate_stokes_basis(
            d, mueller::stokes_basis(Vector3f(-d)), basis);

        for (size_t i = 0; i < 4; ++i) {
            result[i] = 0.f;
            for (size_t j = 0; j < 4; ++j)
                result[i] += R.entry(i, j) *
                             (j == 2 ? -value.entry(0, j) : value.entry(0, j));
        }
    }

    bool m_use_stokes;
};

MI_EXPORT_PLUGIN(LidarIntegrator)
NAMESPACE_END(mitsuba)
