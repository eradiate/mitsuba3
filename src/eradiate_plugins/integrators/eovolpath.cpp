#include <mitsuba/render/eradiate/eovolpath.h>

NAMESPACE_BEGIN(mitsuba)

/**!

.. _integrator-eovolpath:

EO Volumetric path tracer (:monosp:`eovolpath`)
-----------------------------------------------

.. pluginparameters::

 * - max_depth
   - |int|
   - Specifies the longest path depth in the generated output image (where -1 corresponds to
     :math:`\infty`). A value of 1 will only render directly visible light sources. 2 will lead
     to single-bounce (direct-only) illumination, and so on. (Default: -1)

 * - rr_depth
   - |int|
   - Specifies the minimum path depth, after which the implementation will start to use the
     *russian roulette* path termination criterion. (Default: 5)

 * - rr_factor
   - |float|
   - Specifies the maximum probability to keep a path when russian roulette is evaluated.
     (Default: 0.97)

 * - use_ddis
   - |bool|
   - Activate the DDIS variance reduction method. The ``ddis_threshold`` used to determine the
     probability of sampling using the emitter direction is set in the media plugins.
     (Default: false)

 * - use_ddis_surface
   - |bool|
   - Activate ddis for surfaces when ``use_ddis`` is true. (Default: |true|).

 * - use_pbs
   - |bool|
   - Enable prediction-based path splitting (PBS). At each volumetric event,
     the predicted contribution of the ddis scattered direction is used to determine whether
     to split the path into multiple independent copies or to perform russian rouletter.
     Each split path has a proportionally reduced weight. Requires ``use_ddis=true``.
     (Default: |false|)

 * - pbs_min_split_threshold
   - |float|
   - Minimum prediction weight required to trigger a split. Only paths whose predicted weight
     exceeds this value are split. Must be greater than 1 for splitting to produce more than one
     copy. (Default: 3.0)

 * - pbs_max_split_count
   - |int|
   - Maximum number of path copies created at a single splitting event. The actual count is
     ``min(pbs_max_split_count, floor(w_spl))``, where ``w_spl`` is the split prediction weight.
     (Default: 50)

 * - pbs_crit_rr_threshold
   - |float|
   - Weight threshold below which Russian Roulette is applied to split paths. Split paths whose
     current prediction weight falls below this value are stochastically terminated to limit the
     cost of low-weight copies. (Default: 0.33)

 * - pbs_min_rr_threshold
   - |float|
   - Minimum survival probability for split-path Russian Roulette. The survival probability is
     ``max(w_spl, pbs_min_rr_threshold)``, which ensures the kill probability never exceeds
     ``1 - pbs_min_rr_threshold`` and that surviving paths are not reweighted above their pre-split
     weight. (Default: 0.2)

 * - use_nle
   - |bool|
   - Enable the N-tuple Local Estimate (NLE) variance reduction method. Each primary ray is traced as
     a *mother* path. At regular intervals along the mother's trajectory, a *clone* path is forked
     and traced independently to perform additional next-event estimation. Requires ``use_ddis=true``.
     (Default: |false|)

 * - nle_first_clone_depth
   - |int|
   - Scatter depth at which the mother path creates its first clone. Clone creation then recurs
     every ``nle_nee_per_clone`` scatters thereafter. (Default: 5)

 * - nle_max_clone_depth
   - |int|
   - Maximum number of scattering events a clone is allowed to trace before it is terminated.
     Controls the amount of next-event estimation work performed per clone. (Default: 12)

 * - nle_nee_per_clone
   - |int|
   - Interval, in scattering events, between successive clone creation events along the mother
     path. A new clone is spawned every ``nle_nee_per_clone`` scatters starting from
     ``nle_first_clone_depth``. (Default: 11)

 * - hide_emitters
   - |bool|
   - Hide directly visible emitters. (Default: no, i.e. |false|)

This plugin provides a volumetric path tracer catered towards Earth Observation simulations that can
be used to compute solutions of the radiative transfer equation. Its implementation
makes use of multiple importance sampling to combine BSDF and phase function sampling with direct
illumination sampling strategies. On surfaces, it behaves exactly like the standard path tracer.

This integrator has special support for index-matched transmission events (i.e. surface scattering
events that do not change the direction of light). As a consequence, participating media enclosed by
a stencil shape are rendered considerably more efficiently when this shape
has a :ref:`null <bsdf-null>` or :ref:`thin dielectric <bsdf-thindielectric>` BSDF assigned
to it (as compared to, say, a :ref:`dielectric <bsdf-dielectric>` or
:ref:`roughdielectric <bsdf-roughdielectric>` BSDF).

In addition, it implements the VROOM variance reduction methods
:cite:p:`Buras2011EfficientUnbiasedVariance` which reduce noise in the presence of strongly peaked
phase functions. Note that VROOM makes some strong assumptions: there must be a single directional
emitter and the sampler must be independent.
It supports acceleration of media traversal through the use of 3D extremum structures and
piecewise media. It also includes support of overlapping media.

.. warning:: This integrator does not support forward-mode differentiation.
*/
MI_EXPORT_PLUGIN(EOVolumetricPathIntegrator)
NAMESPACE_END(mitsuba)
