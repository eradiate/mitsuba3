import mitsuba as mi
import numpy as np
import pytest


@pytest.fixture(params=["scalar_mono_double", "scalar_mono_polarized_double"])
def double_precision(request):
    if request.param not in mi.variants():
        pytest.skip(f"variant {request.param} is not enabled")
    mi.set_variant(request.param)


@pytest.fixture
def polarized_double():
    if "scalar_mono_polarized_double" not in mi.variants():
        pytest.skip("polarized variant is not enabled")
    mi.set_variant("scalar_mono_polarized_double")


def look_at(origin, target, up=(0, 1, 0)):
    return mi.ScalarTransform4f().look_at(origin=origin, target=target, up=up)


def film(width, height):
    return {
        "type": "hdrfilm",
        "width": width,
        "height": height,
        "pixel_format": "luminance",
        "component_format": "float32",
        "rfilter": {"type": "box"},
    }


def lidar_scene(
    objects,
    origin=(0, 0, 10),
    target=(0, 0, 0),
    rx_origin=None,
    rx_target=None,
    gates=(0.0, 20.0, 100),
    batches=16,
    fov=10.0,
    divergence=0.0,
    polarization=(0, 0, 0),
    stokes=False,
    up=(0, 1, 0),
    **integrator,
):
    n_stokes = 4 if stokes else 1
    return {
        "type": "scene",
        "integrator": {
            "type": "lidar",
            "rr_depth": 1000,
            "use_stokes": stokes,
            **integrator,
        },
        "sensor": {
            "type": "laserbeam",
            "to_world": look_at(origin, target, up),
            "divergence": divergence,
            "polarization": list(polarization),
            "shutter_open": gates[0],
            "shutter_close": gates[1],
            "film": film(gates[2], 2 * n_stokes * batches),
        },
        "receiver": {
            "type": "spot",
            "to_world": look_at(rx_origin or origin, rx_target or target, up),
            "cutoff_angle": fov,
            "beam_width": fov,
            "intensity": 1.0,
        },
        **objects,
    }


def render(kdict, spp, seed=0):
    """
    Return the mean signal and its standard error, with shape (order, stokes, gate).
    """
    stokes = kdict["integrator"].get("use_stokes", False)
    data = np.array(mi.render(mi.load_dict(kdict), spp=spp, seed=seed))
    data = data.reshape((-1, 2, 4 if stokes else 1, data.shape[1]))
    return data.mean(axis=0), data.std(axis=0, ddof=1) / np.sqrt(len(data))


def ground(reflectance=0.5, to_world=None):
    transform = mi.ScalarTransform4f() if to_world is None else to_world
    return {
        "type": "rectangle",
        "to_world": transform @ mi.ScalarTransform4f().scale(1e3),
        "bsdf": {"type": "diffuse", "reflectance": reflectance},
    }


def slab(sigma_t, phase, albedo=1.0, half_size=(50, 50, 1), **medium):
    return {
        "type": "cube",
        "to_world": mi.ScalarTransform4f().scale(list(half_size)),
        "bsdf": {"type": "null"},
        "interior": {
            "type": "homogeneous",
            "albedo": albedo,
            "sigma_t": sigma_t,
            "phase": phase,
            **medium,
        },
    }


def peaked_phase():
    mu = np.cos(np.linspace(np.pi, 0, 501))
    g = 0.95
    values = (1 - g**2) / (1 + g**2 - 2 * g * mu) ** 1.5 + 0.05
    return {
        "type": "tabphase_irregular",
        "nodes": ",".join(map(str, mu)),
        "values": ",".join(map(str, values)),
    }


def test_construct(double_precision):
    integrator = mi.load_dict({"type": "lidar"})
    assert "LidarIntegrator" in str(integrator)

    with pytest.raises(RuntimeError, match="polarization"):
        mi.load_dict({"type": "laserbeam", "polarization": [1, 1, 0]})

    with pytest.raises(RuntimeError, match="divergence"):
        mi.load_dict({"type": "laserbeam", "divergence": -1.0})


def test_invalid_scene(double_precision):
    # Wrong number of rows
    kdict = lidar_scene({"ground": ground()})
    kdict["sensor"]["film"]["height"] = 3
    with pytest.raises(RuntimeError, match="multiple"):
        mi.render(mi.load_dict(kdict), spp=16)

    # Empty range interval
    kdict = lidar_scene({"ground": ground()}, gates=(1.0, 1.0, 10))
    with pytest.raises(RuntimeError, match="interval"):
        mi.render(mi.load_dict(kdict), spp=16)

    # An additional light source would be mistaken for the receiver
    kdict = lidar_scene({"ground": ground(), "sun": {"type": "directional"}})
    with pytest.raises(RuntimeError, match="single emitter"):
        mi.render(mi.load_dict(kdict), spp=16)


def test_laserbeam_profile(double_precision):
    """The angular distribution of rays matches a Gaussian beam."""
    divergence = 2.0
    sensor = mi.load_dict({"type": "laserbeam", "divergence": divergence})
    rng = np.random.default_rng(0)
    samples = rng.random((20000, 2))
    d = np.array(
        [np.array(sensor.sample_ray(0.0, 0.5, [0.5, 0.5], s)[0].d) for s in samples]
    )
    r = np.hypot(d[:, 0], d[:, 1]) / d[:, 2] / np.tan(np.deg2rad(divergence))
    # Encircled energy: 1 - exp(-2 r^2)
    for x in (0.25, 0.5, 1.0):
        expected = 1 - np.exp(-2 * x**2)
        sigma = np.sqrt(expected * (1 - expected) / len(samples))
        assert abs(np.mean(r < x) - expected) < 4 * sigma


@pytest.mark.parametrize("distance, fov", [(100.0, 1.0), (4.2e5, 2e-3)])
def test_flat_target(double_precision, distance, fov):
    """A Lambertian plane returns rho / (pi r^2) in a single gate."""
    gates = (distance - 10.25, distance + 9.75, 40)  # Gate width: 0.5
    kdict = lidar_scene(
        {"ground": ground(0.3)}, origin=(0, 0, distance), gates=gates, fov=fov
    )
    mean, _ = render(kdict, spp=64)
    expected = np.zeros(gates[2])
    expected[20] = 0.3 / (np.pi * distance**2)
    np.testing.assert_allclose(mean[0, 0], expected, rtol=1e-5, atol=1e-12 * expected[20])
    assert np.all(mean[1] == 0.0)


def test_tilted_target(double_precision):
    """The return of a Gaussian beam on a slope is a Gaussian waveform."""
    distance, divergence, slope = 1000.0, 0.5, 20.0
    width = distance * np.tan(np.deg2rad(divergence)) * np.tan(np.deg2rad(slope))
    gates = (distance - 3 * width, distance + 3 * width, 60)
    to_world = mi.ScalarTransform4f().rotate([0, 1, 0], slope)
    kdict = lidar_scene(
        {"ground": ground(1.0, to_world)},
        origin=(0, 0, distance),
        gates=gates,
        divergence=divergence,
        fov=5.0,
    )
    mean, _ = render(kdict, spp=200000)
    signal = mean[0, 0]
    r = np.linspace(*gates[:2], gates[2] + 1)
    r = 0.5 * (r[1:] + r[:-1]) - distance

    mean_range = np.average(r, weights=signal)
    std = np.sqrt(np.average((r - mean_range) ** 2, weights=signal))
    # Gaussian profile exp(-2 x^2 / w^2): the standard deviation is w / 2
    assert abs(mean_range) < 0.02 * width
    np.testing.assert_allclose(std, width / 2, rtol=0.02)
    expected = np.cos(np.deg2rad(slope)) / (np.pi * distance**2)
    np.testing.assert_allclose(signal.sum(), expected, rtol=0.01)


def test_slab_lidar_equation(double_precision):
    """Single scattering in a homogeneous slab follows the lidar equation."""
    sigma_t, albedo = 0.8, 0.7
    gates = (8.5, 11.5, 30)
    kdict = lidar_scene(
        {"slab": slab(sigma_t, {"type": "isotropic"}, albedo)}, gates=gates
    )
    mean, err = render(kdict, spp=400000)

    edges = np.linspace(*gates[:2], gates[2] + 1)
    expected = []
    for r0, r1 in zip(edges[:-1], edges[1:]):
        r = np.linspace(r0, r1, 201)
        r = 0.5 * (r[1:] + r[:-1])
        f = albedo * sigma_t / (4 * np.pi) * np.exp(-2 * sigma_t * (r - 9.0)) / r**2
        expected.append(np.sum(np.where((r > 9) & (r < 11), f, 0.0)) * (r1 - r0) / 200)
    expected = np.array(expected)

    inside = expected > 0
    assert np.all(mean[0, 0][~inside] == 0.0)
    z = (mean[0, 0] - expected)[inside] / err[0, 0][inside]
    # Errors are Student-distributed (15 degrees of freedom)
    assert np.max(np.abs(z)) < 5.0
    assert np.sqrt(np.mean(z**2)) < 1.6


@pytest.mark.parametrize("seed", range(8))
def test_oblique_beam(double_precision, seed):
    """Tabulated phase functions are supported for any pointing direction."""
    rng = np.random.default_rng(seed)
    origin = 10.0 * np.array([*rng.uniform(-0.5, 0.5, 2), 1.0])
    signals = []
    for phase in [
        {"type": "isotropic"},
        {"type": "tabphase_irregular", "nodes": "-1, 0, 1", "values": "1, 1, 1"},
    ]:
        kdict = lidar_scene(
            {"slab": slab(0.5, phase)}, origin=list(origin), max_depth=2
        )
        signals.append(render(kdict, spp=20000)[0].sum())
    np.testing.assert_allclose(signals[1], signals[0], rtol=0.05)


@pytest.mark.parametrize(
    "options",
    [
        {},
        {"use_ddis": True},
        {"use_ddis": True, "use_pbs": True},
        {"use_ddis": True, "use_pbs": True, "use_nle": True},
    ],
    ids=["plain", "ddis", "pbs", "vroom"],
)
def test_energy_closure(double_precision, options):
    """
    The signal summed over all gates matches the steady-state solution, with
    any variance reduction method.
    """
    objects = {
        "slab": slab(1.0, peaked_phase(), ddis_threshold=0.1),
        "ground": ground(0.8, mi.ScalarTransform4f().translate([0, 0, -2])),
    }
    # Paths of up to 200 units: the remainder is negligible
    kdict = lidar_scene(objects, gates=(0.0, 100.0, 50), max_depth=30, **options)
    data = np.array(mi.render(mi.load_dict(kdict), spp=160000))
    data = data.reshape((16, -1)).sum(axis=1)
    mean, err = data.mean(), data.std(ddof=1) / 4

    # Reference: lidar replaced by a radiance meter
    kdict["integrator"] = {
        "type": "eovolpath",
        "rr_depth": 1000,
        "max_depth": 30,
        "use_ddis": True,
    }
    kdict["sensor"] = {
        "type": "radiancemeter",
        "origin": [0, 0, 10],
        "direction": [0, 0, -1],
        "film": film(1, 1),
    }
    scene = mi.load_dict(kdict)
    ref = np.array(
        [np.array(mi.render(scene, spp=20000, seed=i)).item() for i in range(16)]
    )
    ref_err = ref.std(ddof=1) / 4
    assert abs(mean - ref.mean()) < 4.5 * np.hypot(err, ref_err)


def test_range_truncation(double_precision):
    """Dropping paths that exceed the last gate does not affect other gates."""
    objects = {
        "slab": slab(2.0, {"type": "isotropic"}),
        "ground": ground(0.9, mi.ScalarTransform4f().translate([0, 0, -1.5])),
    }
    long, long_err = render(
        lidar_scene(objects, gates=(0.0, 60.0, 120), fov=20.0), spp=200000
    )
    short, short_err = render(
        lidar_scene(objects, gates=(0.0, 12.0, 24), fov=20.0), spp=200000, seed=1
    )
    err = np.hypot(long_err[:, 0, :24], short_err[:, 0])
    valid = err > 0
    z = (long[:, 0, :24] - short[:, 0])[valid] / err[valid]
    assert np.max(np.abs(z)) < 5.0


def test_reproducible(double_precision):
    """Results only depend on the seed, not on thread scheduling."""
    kdict = lidar_scene({"slab": slab(1.0, {"type": "isotropic"}), "g": ground()})
    a, _ = render(kdict, spp=5000, seed=1)
    b, _ = render(kdict, spp=5000, seed=1)
    c, _ = render(kdict, spp=5000, seed=2)
    np.testing.assert_array_equal(a, b)
    assert not np.array_equal(a, c)


def scan_scene(beams, **kwargs):
    """Like lidar_scene(), with one pulse per item of ``beams`` (look_at arguments)."""
    kdict = lidar_scene(
        {"slab": slab(1.0, {"type": "isotropic"}), "g": ground()}, **kwargs
    )
    to_worlds = mi.TensorXf(np.array([np.array(look_at(*b).matrix) for b in beams]))
    del kdict["sensor"]["to_world"]
    kdict["sensor"]["to_worlds"] = to_worlds
    kdict["sensor"]["film"]["height"] *= len(beams)
    kdict["receiver"] = {
        "type": "lidarreceiver",
        "to_worlds": to_worlds,
        "fov": kdict["receiver"]["cutoff_angle"],
    }
    return kdict


BEAMS = [
    ((0, 0, 10), (0, 0, 0), (0, 1, 0)),
    ((3, 1, 9), (0, 0.5, 0), (1, 0, 0)),
    ((-2, 4, 12), (1, 1, 0), (0, 1, 1)),
]


def test_receiver(double_precision):
    """The receiver is equivalent to a spot with a sharp cutoff."""
    kwargs = {"divergence": 3.0, "fov": 2.0, "batches": 4}
    origin, target, up = BEAMS[1]
    spot = lidar_scene(
        {"slab": slab(1.0, {"type": "isotropic"}), "g": ground()},
        origin=origin,
        target=target,
        up=up,
        **kwargs,
    )
    expected, _ = render(spot, spp=4000)
    result, _ = render(scan_scene([BEAMS[1]], **kwargs), spp=4000)
    assert expected.sum() > 0.0
    np.testing.assert_allclose(result, expected, rtol=1e-5)


@pytest.mark.parametrize("sampler", ["independent", "multijitter"])
def test_scan(double_precision, sampler):
    """Firing pulses together or separately yields the same results."""
    kwargs = {
        "divergence": 3.0,
        "fov": 5.0,
        "batches": 4,
        "stokes": "polarized" in mi.variant(),
        "polarization": (1, 0, 0),
    }

    def run(beams, seed):
        kdict = scan_scene(beams, **kwargs)
        kdict["sensor"]["sampler"] = {"type": sampler}
        return np.array(mi.render(mi.load_dict(kdict), spp=1024, seed=seed))

    scan = run(BEAMS, seed=2).reshape((len(BEAMS), -1, 100))
    for i, beam in enumerate(BEAMS):
        single = run([beam], seed=2 * len(BEAMS) + i)[..., 0]
        assert single.sum() > 0.0
        np.testing.assert_array_equal(scan[i], single)


def test_scan_update(double_precision):
    """Pulses can be replaced without reloading the scene."""
    kwargs = {"batches": 4, "fov": 5.0}
    scene = mi.load_dict(scan_scene(BEAMS[:2], **kwargs))
    params = mi.traverse(scene)
    other = scan_scene(BEAMS[1:], **kwargs)
    for name in ["sensor", "receiver"]:
        params[f"{name}.to_worlds"] = other["sensor"]["to_worlds"]
    params.update()
    np.testing.assert_array_equal(
        np.array(mi.render(scene, spp=400)),
        np.array(mi.render(mi.load_dict(other), spp=400)),
    )


def test_invalid_scan(double_precision):
    kdict = scan_scene(BEAMS)
    identity = np.eye(4)[np.newaxis]
    for plugin in ["sensor", "receiver"]:
        for value in [np.eye(4), 2.0 * identity, np.nan * identity, identity[:0]]:
            with pytest.raises(RuntimeError, match="to_worlds|rotation"):
                mi.load_dict({**kdict[plugin], "to_worlds": mi.TensorXf(value)})
        with pytest.raises(RuntimeError, match="exclusive"):
            mi.load_dict({**kdict[plugin], "to_world": mi.ScalarTransform4f()})

    kdict["receiver"]["to_worlds"] = mi.TensorXf(identity)
    with pytest.raises(RuntimeError, match="same number"):
        render(kdict, spp=4)
    kdict = scan_scene(BEAMS)
    kdict["sensor"]["film"]["height"] -= 2
    with pytest.raises(RuntimeError, match="multiple"):
        render(kdict, spp=4)


# ------------------------------------------------------------------------------
#                                 Polarization
# ------------------------------------------------------------------------------


@pytest.mark.parametrize("polarization", [(1, 0, 0), (0, 1, 0), (0.6, 0, 0.8)])
def test_rayleigh_backscatter(polarized_double, polarization):
    """
    Exact backscattering by dipoles preserves linear polarization along the up
    axis. In a frame that keeps the same up axis, U and V change sign.
    """
    kdict = lidar_scene(
        {"slab": slab(0.1, {"type": "rayleigh_polarized"})},
        polarization=polarization,
        stokes=True,
        max_depth=2,
        up=(0.3, 1, 0),
    )
    mean, _ = render(kdict, spp=20000)
    stokes = mean[0].sum(axis=-1)
    q, u, v = polarization
    np.testing.assert_allclose(stokes / stokes[0], [1, q, -u, -v], atol=1e-5)


def to_stokes(e, k, up):
    """
    Stokes vector of a field E travelling along k, relative to the up axis.
    """
    x = up - k * np.dot(up, k)
    x /= np.linalg.norm(x)
    y = np.cross(k, x)
    ex, ey = np.dot(e, x), np.dot(e, y)
    return np.array(
        [
            abs(ex) ** 2 + abs(ey) ** 2,
            abs(ex) ** 2 - abs(ey) ** 2,
            2 * np.real(ex * np.conj(ey)),
            2 * np.imag(ex * np.conj(ey)),
        ]
    )


@pytest.mark.parametrize(
    "polarization", [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0.48, 0.64, 0.6)]
)
def test_rayleigh_bistatic(polarized_double, polarization):
    """
    Single scattering by dipoles in a skewed bistatic configuration matches a
    solution based on the scattered electric field.
    """
    tx, rx = np.array([-8.0, 1.0, 6.0]), np.array([5.0, 3.0, 9.0])
    up = np.array([0.2, 1.0, 0.1])
    sigma_t = 0.01
    half_size = 0.5
    kdict = lidar_scene(
        {
            "slab": slab(
                sigma_t, {"type": "rayleigh_polarized"}, half_size=[half_size] * 3
            )
        },
        origin=list(tx),
        target=(0, 0, 0),
        rx_origin=list(rx),
        rx_target=(0, 0, 0),
        up=list(up),
        fov=20.0,
        polarization=polarization,
        stokes=True,
        max_depth=2,
        gates=(0.0, 20.0, 1),
    )
    mean, err = render(kdict, spp=400000)

    # Emitted field: incoherent sum of a polarized and an unpolarized part
    k_in = -tx / np.linalg.norm(tx)
    x = up - k_in * np.dot(up, k_in)
    x /= np.linalg.norm(x)
    y = np.cross(k_in, x)
    q, u, v = polarization
    degree = np.linalg.norm(polarization)
    fields = [(0.5 * (1 - degree), x), (0.5 * (1 - degree), y)]
    if degree > 0:
        ex = np.sqrt(0.5 * (1 + q / degree))
        ey = (
            np.sqrt(0.5 * (1 - q / degree)) * np.exp(-1j * np.arctan2(v, u))
            if ex < 1
            else 0.0
        )
        field = ex * x + ey * y
        np.testing.assert_allclose(to_stokes(field, k_in, up)[1:] * degree, (q, u, v), atol=1e-12)
        fields.append((degree, field))

    # Integrate along the part of the beam inside the cube
    t_max = half_size / np.max(np.abs(k_in))
    t = np.linspace(-t_max, t_max, 401)
    t = 0.5 * (t[1:] + t[:-1])
    expected = np.zeros(4)
    for p in t[:, np.newaxis] * k_in:
        r = np.linalg.norm(rx - p)
        k_out = (rx - p) / r
        exit_length = np.min(
            (np.sign(k_out) * half_size - p) / k_out
        )  # Distance to the cube boundary
        path = np.linalg.norm(p + t_max * k_in) + exit_length
        for weight, e in fields:
            scattered = e - k_out * np.dot(k_out, e)
            expected += (
                weight
                * to_stokes(scattered, k_out, up)
                * np.exp(-sigma_t * path)
                / r**2
            )
    expected *= 3 / (8 * np.pi) * sigma_t * (t[1] - t[0])

    result, error = mean[0, :, 0], err[0, :, 0]
    assert np.all(np.abs(result - expected) < 5.0 * error + 1e-5 * expected[0])
    assert error[0] < 0.02 * expected[0]


def test_reciprocity(polarized_double):
    """
    With multiple scattering, the response to the polarization of the laser
    matches the Stokes vector obtained after swapping the laser and receiver,
    as computed by the steady-state integrator.
    """
    a, b = (5.0, 3.0, 9.0), (-8.0, 1.0, 6.0)
    up = (0, 1, 0)
    fov = 8.0
    objects = {"slab": slab(0.7, {"type": "rayleigh_polarized"}, half_size=(3, 3, 3))}
    transport = {"rr_depth": 1000, "max_depth": 8}

    # Light emitted at b and received at a
    scene = mi.load_dict(
        {
            "type": "scene",
            "integrator": {
                "type": "stokes_moment",
                "use_stokes": True,
                "nested": {"type": "eovolpath", **transport},
            },
            "sensor": {
                "type": "radiancemeter",
                "to_world": look_at(a, (0, 0, 0), up),
                "film": film(1, 1),
            },
            "laser": {
                "type": "spot",
                "to_world": look_at(b, (0, 0, 0), up),
                "cutoff_angle": fov,
                "beam_width": fov,
                "intensity": 1.0,
            },
            **objects,
        }
    )
    ref = []
    for i in range(16):
        mi.render(scene, spp=40000, seed=i)
        splits = dict(scene.sensors()[0].film().bitmap().split())
        ref.append([np.array(splits[f"nested.S{j}"]).ravel()[0] for j in range(4)])
    ref, ref_err = np.mean(ref, axis=0), np.std(ref, axis=0, ddof=1) / 4
    # The reference axis of 'stokes_moment' is orthogonal to the up axis
    ref[1:3] *= -1

    # Light emitted at a and received at b
    result, error = [], []
    for polarization in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        kdict = lidar_scene(
            objects,
            origin=a,
            rx_origin=b,
            fov=fov,
            gates=(0.0, 200.0, 1),
            polarization=polarization,
            **transport,
        )
        mean, err = render(kdict, spp=640000)
        result.append(mean.sum())
        error.append(np.linalg.norm(err))
    result, error = np.array(result), np.array(error)

    # First row of the Mueller matrix M, to compare with P * transpose(M) * P
    result[1:] -= result[0]
    error[1:] = np.hypot(error[1:], error[0])
    result[2] *= -1
    assert np.all(np.abs(ref[1:3]) > 10 * ref_err[1:3])  # Nontrivial check
    assert np.max(np.abs(result - ref) / np.hypot(error, ref_err)) < 4.5
