.. _sec-eradiate-emitters:

Emitters
========

The Eradiate kernel provides a custom astronomical object emitter to model solar
and celestial radiation sources. It is designed to simulate top-of-atmosphere
boundary conditions where the illumination source subtends a finite solid angle.

It also provides distant emitters restricted to a target shape, which limit light
tracing (see :ref:`paccumulator <integrator-paccumulator>`) to a region of
interest:

- ``directionaltarget`` — a directional source which only illuminates its target.
- ``isotropictarget`` — an isotropic source of uniform radiance which only
  illuminates its target.
