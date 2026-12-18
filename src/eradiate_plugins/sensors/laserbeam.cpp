#include <mitsuba/core/properties.h>
#include <mitsuba/core/transform.h>
#include <mitsuba/render/eradiate/beams.h>
#include <mitsuba/render/mueller.h>
#include <mitsuba/render/sensor.h>

NAMESPACE_BEGIN(mitsuba)

/**!

.. _sensor-laserbeam:

Laser beam (:monosp:`laserbeam`)
--------------------------------

.. pluginparameters::

 * - to_world
   - |transform|
   - Laser-to-world transformation. The beam axis is +Z and the polarization
     reference ("up") axis is +Y in local coordinates. It is limited to
     rotations and translations. (Default: identity)

 * - to_worlds
   - |tensor|
   - Transformations of all pulses of a scan, as an array of shape
     :math:`(N, 4, 4)`. Replaces ``to_world``. The time of sampled rays selects
     the pulse.
   - |exposed|

 * - divergence
   - |float|
   - Half-angle, in degrees, at which the radiant intensity of the Gaussian
     beam drops to :math:`1/e^2` of its value on the axis. Zero yields a
     collimated beam. (Default: 0)

 * - polarization
   - |vector|
   - Normalized Stokes components :math:`(Q, U, V) / I` of the emitted light,
     relative to the up axis. Only relevant in polarized variants.
     (Default: 0, 0, 0, i.e. unpolarized)

This sensor samples rays distributed like the photons emitted by a laser. It is
designed for the :ref:`lidar <integrator-lidar>` integrator, which traces light
paths in reverse, from the laser to the receiver. The state of polarization of
the laser is then part of the sensor response: the returned ray weight is the
Mueller matrix of an analyzer matching the laser, rather than a source term.

*/

MI_VARIANT class LaserBeam final : public Sensor<Float, Spectrum> {
public:
    MI_IMPORT_BASE(Sensor, m_film, m_needs_sample_2, m_needs_sample_3,
                   sample_wavelengths)
    MI_IMPORT_TYPES()

    LaserBeam(const Properties &props) : Base(props), m_beams(props) {
        ScalarFloat divergence = props.get<ScalarFloat>("divergence", 0.f);
        if (!(divergence >= 0.f && divergence < 90.f))
            Throw("'divergence' must be in [0, 90[ degrees.");
        m_tan_divergence = dr::tan(dr::deg_to_rad(divergence));

        m_polarization =
            props.get<ScalarVector3f>("polarization", ScalarVector3f(0.f));
        if (dr::norm(m_polarization) > 1.f + 1e-5f)
            Throw("'polarization' must have a norm lower than or equal to 1.");

        m_needs_sample_2 = false;
        m_needs_sample_3 = m_tan_divergence > 0.f;
    }

    void traverse(TraversalCallback *cb) override {
        Base::traverse(cb);
        cb->put("to_worlds", m_beams.matrices, ParamFlags::NonDifferentiable);
    }

    void parameters_changed(const std::vector<std::string> &keys = {}) override {
        Base::parameters_changed(keys);
        m_beams.validate();
    }

    std::pair<Ray3f, Spectrum> sample_ray(Float time, Float wavelength_sample,
                                          const Point2f & /*position_sample*/,
                                          const Point2f &aperture_sample,
                                          Mask active) const override {
        MI_MASKED_FUNCTION(ProfilerPhase::EndpointSampleRay, active);

        auto [wavelengths, wav_weight] = sample_wavelengths(
            dr::zeros<SurfaceInteraction3f>(), wavelength_sample, active);

        // Sample exp(-2 r^2 / r0^2) in the plane at unit distance
        Vector3f local_d(0.f, 0.f, 1.f);
        if (m_tan_divergence > 0.f) {
            Float r = m_tan_divergence *
                      dr::sqrt(-.5f * dr::log(1.f - aperture_sample.x()));
            auto [s, c] = dr::sincos(dr::TwoPi<Float> * aperture_sample.y());
            local_d = dr::normalize(Vector3f(r * c, r * s, 1.f));
        }

        LidarBeam<Float> beam = m_beams.beam(time, active);

        Ray3f ray;
        ray.time        = time;
        ray.wavelengths = wavelengths;
        ray.o           = beam.o;
        ray.d           = dr::normalize(
            dr::fmadd(beam.z, local_d.z(),
                      dr::fmadd(beam.y, local_d.y(), beam.x * local_d.x())));

        if constexpr (is_polarized_v<Spectrum>) {
            /* Emitted Stokes vector, rotated to the basis Mitsuba uses for light
               reaching the sensor along -ray.d. Reversing the propagation
               direction flips the sign of U. */
            Vector3f basis =
                dr::normalize(beam.y - ray.d * dr::dot(beam.y, ray.d));
            auto R = mueller::rotate_stokes_basis(
                ray.d, basis, mueller::stokes_basis(Vector3f(-ray.d)));

            Spectrum weight = dr::zeros<Spectrum>();
            for (size_t i = 0; i < 4; ++i) {
                Float value = R.entry(i, 0);
                for (size_t j = 0; j < 3; ++j)
                    value += R.entry(i, j + 1) * m_polarization[j];
                weight.entry(0, i) =
                    unpolarized_spectrum(wav_weight) * (i == 2 ? -value : value);
            }
            return { ray, weight };
        } else {
            return { ray, wav_weight };
        }
    }

    ScalarBoundingBox3f bbox() const override {
        // Return an invalid bounding box
        return ScalarBoundingBox3f();
    }

    std::string to_string() const override {
        std::ostringstream oss;
        oss << "LaserBeam[" << std::endl
            << "  beams = " << m_beams.size() << "," << std::endl
            << "  divergence = "
            << dr::rad_to_deg(dr::atan(m_tan_divergence)) << "," << std::endl
            << "  polarization = " << m_polarization << "," << std::endl
            << "  film = " << string::indent(m_film) << std::endl
            << "]";
        return oss.str();
    }

    MI_DECLARE_CLASS(LaserBeam)

private:
    LidarBeams<Float> m_beams;
    ScalarFloat m_tan_divergence;
    ScalarVector3f m_polarization;
};

MI_EXPORT_PLUGIN(LaserBeam)
NAMESPACE_END(mitsuba)
