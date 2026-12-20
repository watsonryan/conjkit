## @file plane_diagnosis.py
# @brief Attribute measured projection discrepancies on rows 8 and 46 using independent moments.
# @author Watson
"""All intermediate substitutions are diagnostic. None is a candidate estimator."""

from decimal import Decimal as D, localcontext

if __package__:
    from . import moments, native_trace, orbital, projection
else:
    import moments
    import native_trace
    import orbital
    import projection


## @brief Reconcile binary64 capture intermediates in one physical basis, then integrate successive
# measured inputs independently. No estimated residual is an error enclosure.
# @param raw Hash-verified CDM bytes.
# @param inputs Independently decoded state and RTN position covariances in SI.
# @param native Fresh native scalar and geometry observations.
# @param entries Binary engine capture.
# @param archived Adjusted workbook probability.
# @return Decimal ablation results, SI conversion evidence, shifts and signed basis diagnostics.
def audit(raw, inputs, native, entries, archived):
    tokens = []
    names = {"COMMENT HBR", "X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT",
             "CR_R", "CT_R", "CT_T", "CN_R", "CN_T", "CN_N", "TCA", "REF_FRAME"}
    for line in raw.decode("utf-8-sig").splitlines():
        key, separator, value = line.partition("=")
        if separator and key.strip() in names:
            tokens.append([key.strip(), value.strip()])
    with localcontext() as context:
        context.prec = 80
        initial = projection.project(inputs)
        original = moments.disk(*initial)
        values = list(map(D.from_float, inputs))
        delta = [b-a for a, b in zip(values[1:7], values[13:19])]
        dot = projection._dot
        tca = -dot(delta[:3], delta[3:])/dot(delta[3:], delta[3:])
        result = dict(tokens=tokens, tca_s=str(tca), independent_mass=str(original),
                      native_si_equal=all(native["decoded"][f"inputs.{j}"] == x
                                          for j, x in enumerate(inputs, 1)),
                      engine_si_equal=all(native_trace.scalar(entries, "decoded", "inputs", 1, j) == x
                                          for j, x in enumerate(inputs, 1)))
        for call in native["calls"]:
            mode = call["name"]
            stage = call["stages"][0]
            g = stage["geometry"]

            ## @brief Read one saved engine field without narrowing or re-rounding it.
            # @param key Name in the engine stage.
            # @param j One-based column.
            # @return Exact decimal representation of the binary64 input.
            def value(key, j=1):
                return D.from_float(native_trace.scalar(entries, mode, key, 1, j))

            ## @brief Convert a 3-component trace vector.
            # @param key Captured field name.
            # @return Vector of exact decimal components.
            def vector(key):
                return [value(key, j) for j in range(1, 4)]

            axes = [[D.from_float(g[axis+str(j)]) for j in range(1, 4)] for axis in ("u", "v")]
            first, second = vector("r1"), vector("r2")
            offset = value("offset_s")
            shifted = [b-a for a, b in zip(first, second)]
            transport_error = [shifted[j]-delta[j]-offset*delta[j+3] for j in range(3)]
            distance = dot(shifted, shifted).sqrt()
            x, z = vector("xhat"), vector("zhat")
            # The pinned disk uses primary minus secondary and the complete separation norm.
            # Align to the native secondary-minus-primary convention before differencing.
            rotation = [(dot(u, x), dot(u, z)) for u in axes]
            projected = [-distance*r[0] for r in rotation]
            xx, xy, yy = vector("Amat")
            common = [a*(c*xx+d*xy) + b*(c*xy+d*yy)
                      for (a,b),(c,d) in ((rotation[0], rotation[0]), (rotation[0], rotation[1]),
                                          (rotation[1], rotation[1]))]
            minor = 2*(xx*yy-xy*xy)/(xx+yy+((xx-yy)**2+4*xy*xy).sqrt())
            # Keep the source RTN rotation fixed at the input epoch. Updating it at the
            # shifted positions would change the covariance model at the same time as the mean.
            a, b = projection._axes(delta[3:])
            shifted_mass = moments.disk(dot(shifted, a), dot(shifted, b), *initial[2:])
            inertial = [sum(D.from_float(native_trace.scalar(entries, "decoded", key, j, k))
                            for key in ("C1", "C2"))
                        for j in range(1, 4) for k in range(1, j+1)]
            rotated = [projection._form(inertial, u, v) for u, v in ((a, a), (a, b), (b, b))]
            rotated_mass = moments.disk(dot(shifted, a), dot(shifted, b), *rotated, values[0])
            projected_mass = moments.disk(distance, D(0), xx, xy, yy, values[0])
            principal_mass = moments.disk(value("xm"), value("zm"), value("sx")**2,
                                          D(0), value("sz")**2, values[0])
            engine = value("Pc")
            chain = [original, shifted_mass, rotated_mass, projected_mass, principal_mass, engine]
            result[mode] = dict(
                engine_offset_s=str(offset), native_offset_s=g["offset_s"],
                engine_positions_m=[list(map(str, v)) for v in (first, second)],
                relative_translation_roundoff_m=list(map(str, transport_error)),
                engine_axes=[list(map(str, v)) for v in (x, z)],
                common_mean_difference_m=[str(y-D.from_float(g[k]))
                                          for y, k in zip(projected, ("x", "y"))],
                common_covariance_difference_m2=[str(y-D.from_float(g[k]))
                                                 for y, k in zip(common, ("xx", "xy", "yy"))],
                exact_minor_m2=str(minor), engine_minor_m2=str(value("EigL2")),
                engine_major_m2=str(value("EigL1")), engine_principal_mean_m=[
                    str(value("xm")), str(value("zm"))],
                engine_principal_sigma_m=[str(value("sx")), str(value("sz"))],
                branches={k: native_trace.scalar(entries, mode, k)
                          for k in ("eigenFallback", "IsPosDef", "IsRemediated")},
                masses=dict(zip(("independent", "translated", "rotated", "projected", "principal", "engine"),
                                map(str, chain))),
                relative_steps=[str((b-a)/original) for a, b in zip(chain, chain[1:])],
                native_to_independent=orbital.measure(stage["pc"], float(original), orbital.TOL[0]),
                engine_to_adjusted_workbook=orbital.measure(float(engine), archived, orbital.TOL[0])
                if mode == "adjustedPlane" else None)
    return result
