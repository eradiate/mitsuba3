#pragma once

#include <mitsuba/core/object.h>
#include <mitsuba/core/properties.h>
#include <mitsuba/core/transform.h>
#include <drjit/tensor.h>

#include <string_view>

NAMESPACE_BEGIN(mitsuba)

/// Position and axes (the beam is along z) of one beam of a lidar scan
template <typename Float> struct LidarBeam {
    Point<Float, 3> o;
    Vector<Float, 3> x, y, z;
};

/**
 * \brief Beams of a lidar scan, as beam-to-world matrices of shape (N, 4, 4).
 *
 * The laser and the receiver each hold such a list. Beams are selected by the
 * time of rays, which carries the pulse number along light paths.
 */
template <typename Float> struct LidarBeams {
    using ScalarFloat       = dr::scalar_t<Float>;
    using UInt32            = dr::uint32_array_t<Float>;
    using Mask              = dr::mask_t<Float>;
    using TensorXf          = dr::Tensor<DynamicBuffer<Float>>;
    using ScalarTransform4f = AffineTransform<Point<ScalarFloat, 4>>;

    TensorXf matrices;

    /// Read \c to_worlds or, by default, the single beam given by \c to_world
    LidarBeams(const Properties &props) {
        if (props.has_property("to_worlds")) {
            if (props.has_property("to_world"))
                Throw("'to_world' and 'to_worlds' are mutually exclusive.");
            matrices = props.get_any<TensorXf>("to_worlds");
        } else {
            auto m = props.get<ScalarTransform4f>("to_world", ScalarTransform4f())
                         .matrix;
            ScalarFloat data[16];
            for (size_t i = 0; i < 16; ++i)
                data[i] = m.entry(i / 4, i % 4);
            size_t shape[3] = { 1, 4, 4 };
            matrices = TensorXf(dr::load<DynamicBuffer<Float>>(data, 16), 3, shape);
        }
        validate();
    }

    void validate() const {
        if (matrices.ndim() != 3 || matrices.shape(0) == 0 ||
            matrices.shape(1) != 4 || matrices.shape(2) != 4)
            Throw("'to_worlds' must have shape (N, 4, 4), with N > 0.");

        if constexpr (!dr::is_jit_v<Float>) {
            for (size_t i = 0; i < size(); ++i) {
                LidarBeam<Float> b = beam((Float) i);
                // Written so that NaNs are rejected
                if (!(dr::abs(dr::norm(b.x) - 1.f) < 1e-4f &&
                      dr::abs(dr::norm(b.y) - 1.f) < 1e-4f &&
                      dr::abs(dr::norm(b.z) - 1.f) < 1e-4f &&
                      dr::abs(dr::dot(b.x, b.y)) < 1e-4f &&
                      dr::abs(dr::dot(b.y, b.z)) < 1e-4f &&
                      dr::abs(dr::dot(b.z, b.x)) < 1e-4f))
                    Throw("Beam %u: the transformation must be a rotation and a "
                          "translation.", i);
            }
        }
    }

    size_t size() const { return matrices.shape(0); }

    /// Return the beam of the pulse fired at a given time
    LidarBeam<Float> beam(const Float &time, const Mask &active = true) const {
        UInt32 i = UInt32(dr::clip(time, 0.f, (ScalarFloat) (size() - 1))) * 16;
        auto column = [&](uint32_t j) {
            return Vector<Float, 3>(
                dr::gather<Float>(matrices.array(), i + j, active),
                dr::gather<Float>(matrices.array(), i + 4 + j, active),
                dr::gather<Float>(matrices.array(), i + 8 + j, active));
        };
        return { Point<Float, 3>(column(3)), column(0), column(1), column(2) };
    }
};

/// Retrieve the beams of a plugin, or \c nullptr if it has none
template <typename Float>
const LidarBeams<Float> *find_lidar_beams(Object *object) {
    struct Finder final : TraversalCallback {
        void put_value(std::string_view name, void *value, uint32_t,
                       const std::type_info &type) override {
            using TensorXf = typename LidarBeams<Float>::TensorXf;
            // The tensor is the only member of the structure
            static_assert(sizeof(LidarBeams<Float>) == sizeof(TensorXf));
            if (name == "to_worlds" && type == typeid(TensorXf))
                result = (const LidarBeams<Float> *) value;
        }
        void put_object(std::string_view, Object *, uint32_t) override { }
        const LidarBeams<Float> *result = nullptr;
    } finder;
    object->traverse(&finder);
    return finder.result;
}

NAMESPACE_END(mitsuba)
