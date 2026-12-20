## @file hall_branch.py
# @brief Replay pinned Hall branch predicates on observed engine diagnostics only.
# @author Watson
"""No numerical estimator is exposed by this offline reference profile."""
import math

## @brief Named validation profile for the pinned default rule and its four cutoffs.
PROFILE = "cara-4d1d54e6-hall-5810-v1"


## @brief Decode a finite nonnegative observation without treating absence as failure or zero.
# @param value Actual engine scalar, or None for unavailable evidence.
# @return Validated scalar or None.
def measured(value):
    if value is not None and (type(value) not in (float, int) or
                              not math.isfinite(value) or value < 0):
        raise ValueError("invalid Hall diagnostic")
    return value


## @brief Replay the default upstream choice using the actual 5810-node measurements.
# @param leb Measured unit-sphere integral.
# @param active Number of significant contributions at the pinned cutoff.
# @param clipped Effective plane calculation clipped its bounds.
# @param plane Observed effective plane estimate.
# @param surface Observed refined surface value when refinement was required.
# @param nodes Number of Lebedev nodes actually used.
# @param converged Observed convergence status.
# @return Predicted exact branch in tenths, reason and profile. Missing inputs remain unknown.
def reduction(leb, active, clipped, plane, surface, nodes, converged):
    ## @brief Preserve the diagnostic reason and the profile independently of any adoption.
    # @param code Exact comparison branch, zero for failure, None when unknown.
    # @param reason Which test selected the branch.
    # @return Serializable trace.
    def result(code, reason):
        return dict(profile=PROFILE, code=code, reason=reason)

    if converged is False:
        return result(0, "failed")
    if nodes != 5810 or converged is not True or measured(leb) is None:
        return result(None, "unknown_rule_or_result")
    if leb <= 1e-300:
        return result(20, "tiny")
    if measured(active) is None:
        return result(None, "missing_contributions")
    if active > nodes or active != int(active):
        raise ValueError("invalid node count")
    if active <= .025 * nodes:
        if clipped is None:
            return result(None, "missing_clipping")
        if type(clipped) is not bool:
            raise ValueError("invalid clipping flag")
        if clipped:
            return result(26 if measured(plane) is not None else None, "clipped_plane")
        reason = "few_contributions"
    elif leb >= 5e-5:
        reason = "large_mass"
    elif measured(plane) is None:
        return result(None, "missing_plane")
    elif abs(plane-leb) > 1e-2*leb:
        reason = "plane_disagreement"
    else:
        return result(20, "agreement")
    if measured(surface) is None:
        return result(None, "missing_refinement")
    if surface > 1 and measured(plane) is not None:
        return result(26, "surface_above_one")
    return result(25, reason)


## @brief Apply this diagnostic to a pinned full call, with no defaults for unknown fields.
# @param get Accessor for one engine call's normalized binary64 and logical scalar paths.
# @return A diagnostic independent of the reported method code.
def captured(get):
    prefix = "out.Nc2DInfo."
    # PcMultiStep records the arguments passed to Pc2D_Hall before it applies defaults.
    nodes = get("out.Nc2DParams.deg_Lebedev")
    if nodes != 5810:
        return dict(profile=PROFILE, code=None, reason="unknown_rule_or_result")
    return reduction(get(prefix+"PcLeb"), get(prefix+"LebNumb"),
                     get(prefix+"PcCPInfo.ClipBoundSet"), get(prefix+"PcCP"),
                     get(prefix+"PcUS"), nodes, get(prefix+"Converged"))
