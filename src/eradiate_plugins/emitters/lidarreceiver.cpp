#include <mitsuba/core/properties.h>
#include <mitsuba/render/emitter.h>
#include <mitsuba/render/eradiate/beams.h>

NAMESPACE_BEGIN(mitsuba)

/**!

.. _emitter-lidarreceiver:

LiDAR receiver (:monosp:`lidarreceiver`)
----------------------------------------

.. pluginparameters::

 * - to_world
   - |transform|
   - Receiver-to-world transformation, limited to rotations and translations.
     The optical axis is +Z in local coordinates. (Default: identity)

 * - to_worlds
   - |tensor|
   - Transformations of all pulses of a scan, as an array of shape
     :math:`(N, 4, 4)`. Replaces ``to_world``.
   - |exposed|

 * - fov
   - |float|
   - Half-angle of the field of view, in degrees. (Default: 1)

 * - area
   - |float|
   - Area of the aperture, in squared scene units. (Default: 1)

This emitter represents the receiver of a LiDAR for the
:ref:`lidar <integrator-lidar>` integrator, which traces light paths in reverse.
It is point-like and has a uniform circular field of view. The time of the
illuminated point selects the pulse.

*/

MI_VARIANT class LidarReceiver final : public Emitter<Float, Spectrum> {
public:
    MI_IMPORT_BASE(Emitter, m_flags)
    MI_IMPORT_TYPES()

    LidarReceiver(const Properties &props) : Base(props), m_beams(props) {
        m_flags = +EmitterFlags::DeltaPosition;

        ScalarFloat fov = props.get<ScalarFloat>("fov", 1.f);
        if (!(fov > 0.f && fov < 90.f))
            Throw("'fov' must be in ]0, 90[ degrees.");
        m_cos_fov = dr::cos(dr::deg_to_rad(fov));

        m_area = props.get<ScalarFloat>("area", 1.f);
        if (!(m_area >= 0.f))
            Throw("'area' must be positive.");
    }

    void traverse(TraversalCallback *cb) override {
        Base::traverse(cb);
        cb->put("to_worlds", m_beams.matrices, ParamFlags::NonDifferentiable);
    }

    void parameters_changed(const std::vector<std::string> &keys = {}) override {
        Base::parameters_changed(keys);
        m_beams.validate();
    }

    std::pair<DirectionSample3f, Spectrum>
    sample_direction(const Interaction3f &it, const Point2f & /*sample*/,
                     Mask active) const override {
        MI_MASKED_FUNCTION(ProfilerPhase::EndpointSampleDirection, active);

        LidarBeam<Float> beam = m_beams.beam(it.time, active);

        DirectionSample3f ds;
        ds.p       = beam.o;
        ds.n       = 0.f;
        ds.uv      = 0.f;
        ds.pdf     = 1.f;
        ds.time    = it.time;
        ds.delta   = true;
        ds.emitter = this;
        ds.d       = ds.p - it.p;
        ds.dist    = dr::norm(ds.d);
        ds.d *= dr::rcp(ds.dist);

        return { ds, eval_direction(it, ds, active) };
    }

    Float pdf_direction(const Interaction3f &, const DirectionSample3f &,
                        Mask) const override {
        return 0.f;
    }

    Spectrum eval_direction(const Interaction3f &it, const DirectionSample3f &ds,
                            Mask active) const override {
        LidarBeam<Float> beam = m_beams.beam(it.time, active);
        active &= -dr::dot(ds.d, beam.z) > m_cos_fov;
        UnpolarizedSpectrum value(m_area * dr::square(dr::rcp(ds.dist)));
        return depolarizer<Spectrum>(value & active);
    }

    Spectrum eval(const SurfaceInteraction3f &, Mask) const override {
        return 0.f;
    }

    ScalarBoundingBox3f bbox() const override {
        // Like for other point-like emitters, the position is not bounded
        return ScalarBoundingBox3f();
    }

    std::string to_string() const override {
        std::ostringstream oss;
        oss << "LidarReceiver[" << std::endl
            << "  beams = " << m_beams.size() << "," << std::endl
            << "  fov = " << dr::rad_to_deg(dr::acos(m_cos_fov)) << ","
            << std::endl
            << "  area = " << m_area << std::endl
            << "]";
        return oss.str();
    }

    MI_DECLARE_CLASS(LidarReceiver)

private:
    LidarBeams<Float> m_beams;
    ScalarFloat m_cos_fov;
    ScalarFloat m_area;
};

MI_EXPORT_PLUGIN(LidarReceiver)
NAMESPACE_END(mitsuba)
