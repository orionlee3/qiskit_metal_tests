"""One-sided flux-line T, shared by TransmonCrossArms and TransmonHCoupler.

Metal's TransmonCrossFL feeds its T bar from the middle and shorts both ends
to ground. The current then splits and runs both ways along the bar, and with
the SQUID loop centred on the bar the two halves put equal and opposite flux
through it: by mirror symmetry the mutual inductance is zero.

Here the stem joins the bar at one end, and only the bar's other end is
shorted to ground; the etch wraps round the fed end. All the bias current runs
one way along the whole bar, past the whole loop. The bar stays centred on
the SQUID, so the loop sees its full length.

The stem then widens from the T's trace (t_width / t_gap) to the routed
line's (t_end_width / t_end_gap) along a linear taper t_taper_length long,
ending t_stem_length from the bar's centre line, where the pin is. The pin
sits the same distance from the SQUID as Metal's T's, so the stem keeps its
length, and the route meets the pin at its own width with no step.

Component frame, before rotation (SQUID above, +y; current from the pin):

           ground (pocket edge, SQUID above)
       - - - - - - - - - - - - - - - - - -    <- t_inductive_gap of ground
       :  +=========================+ground    <- bar: t_top long, t_width wide
       :  |   |  ---> current           (short to ground at this end only)
       :  |   |
          \\    /   <- taper, t_taper_length long
         \\      /
          pin       (t_end_width, t_end_gap)
"""

from qiskit_metal import draw

FLUX_T_DEFAULTS = dict(
    t_one_sided=True,  # False: Metal's symmetric T (both ends to ground)
    t_stem_length="30um",  # bar centre line to the pin (Metal's T: 30 um)
    t_taper_length="0um",  # 0: no taper, the pin has the T's width and gap
    t_end_width="",  # trace width at the pin; empty: t_width
    t_end_gap="",  # gap at the pin; empty: t_gap
)


def flux_t_options(component):
    """Parsed T options of a component, with FLUX_T_DEFAULTS for the
    one-sided T options its fl_options leave out."""
    raw = component.options.fl_options
    pf = component.p.fl_options
    out = {k: pf[k] for k in ("t_top", "t_offset", "t_inductive_gap", "t_width", "t_gap")}
    for key, default in FLUX_T_DEFAULTS.items():
        value = raw.get(key, default)
        if key == "t_one_sided":
            out[key] = str(value).strip().lower() in ("true", "1", "yes")
        else:
            out[key] = component.parse_value(value) if value != "" else None
    if out["t_end_width"] is None:
        out["t_end_width"] = out["t_width"]
    if out["t_end_gap"] is None:
        out["t_end_gap"] = out["t_gap"]
    return out


def one_sided_flux_t(pf, y_bar):
    """Metal and etch polygons, and the pin line, of a one-sided T whose bar
    centre line is at y = y_bar (component frame, units of the design).

    The bar runs from x = -t_top/2 (fed end, where the stem joins) to
    +t_top/2 (shorted to ground). Returns (metal, etch, pin_points)."""
    t, w, g = pf["t_top"], pf["t_width"], pf["t_gap"]
    W, G = pf["t_end_width"], pf["t_end_gap"]
    stem, taper = pf["t_stem_length"], pf["t_taper_length"]
    if not 0 <= taper < stem - w / 2:
        raise ValueError(
            f"flux T: t_taper_length {taper} must leave room in the {stem} stem below the bar"
        )
    if W < w or W + 2 * G < w + 2 * g:
        raise ValueError("flux T: the taper must widen (t_end_width / t_end_gap >= t_width / t_gap)")
    xs = -t / 2 + w / 2  # stem centre, flush with the fed end of the bar
    y_taper = y_bar - (stem - taper)  # where the straight stem starts to widen
    y_pin = y_bar - stem

    def trace(half_w, half_W):
        parts = [
            draw.Polygon([(-t / 2, y_bar - w / 2), (t / 2, y_bar - w / 2),
                          (t / 2, y_bar + w / 2), (-t / 2, y_bar + w / 2)]),
            draw.Polygon([(xs - half_w, y_taper), (xs + half_w, y_taper),
                          (xs + half_w, y_bar), (xs - half_w, y_bar)]),
        ]
        if taper > 0:
            parts.append(draw.Polygon([(xs - half_W, y_pin), (xs + half_W, y_pin),
                                       (xs + half_w, y_taper), (xs - half_w, y_taper)]))
        return draw.shapely.ops.unary_union(parts)

    metal = trace(w / 2, W / 2)
    # Etch: the trace grown by the gap, except at the bar's shorted end (+x),
    # where the metal runs straight into the ground plane.
    etch = draw.shapely.ops.unary_union([
        draw.Polygon([(-t / 2 - g, y_bar - w / 2 - g), (t / 2, y_bar - w / 2 - g),
                      (t / 2, y_bar + w / 2 + g), (-t / 2 - g, y_bar + w / 2 + g)]),
        trace(w / 2 + g, W / 2 + G),
    ])
    return metal, etch, [(xs, y_bar), (xs, y_pin)]
