"""Airbridges over the CPW routes, for the GDS export, to the MIT LL SQP3.1
bridge rules (DRM 4.1.7).

MIT LL's standard bridge (load_bridge(), from their example GDS) is a
12-vertex "dogbone" on QBR with a QRR contact under each end. Its crossover
is 27 um long and 7.5 um wide (Bin 2), so it clears a 10 / 6 um CPW (22 um
across) with both contacts on the ground plane either side:

        ground  |gap| trace |gap|  ground
       +-----+                       +-----+
       | RR  |=======================| RR  |   <- QBR, contacts on QRR
       +-----+                       +-----+
       |<------------ 53 um ------------->|

place_bridges() puts one across the middle of each pitch-long stretch of
every straight, axis-aligned run of every route, so they are at least a pitch
apart along the line and none sits on a fillet. A bridge that breaks a rule
(bridge_problems()) is slid along its run, and dropped if no position works.

All coordinates in um, origin at the chip centre.
"""

import math

import gdstk
import numpy as np
import shapely
from shapely import affinity
from shapely.geometry import Polygon, box
from shapely.ops import unary_union

from capacitance import fillet_path
from squid_cell import M1_GRID_UM, on_grid

RR_LAYER = 30  # QRR, contact between bridge and base metal
BR_LAYER = 31  # QBR, bridge metal
BR_SPACE_UM = 5.0  # BR.S.1
RR_BR_ENCLOSURE_UM = 1.5  # RR.BR.E.1: BR tether round each contact
RR_M1_ENCLOSURE_UM = 1.5  # RR.M1.E.1: base metal round each contact
CHIP_EDGE_SPACE_UM = 200.0  # BR.CE.E.1
_EPS = 1e-6


def load_bridge(path, cell_name):
    """MIT LL's bridge cell from their GDS. In its coordinates the bridge
    spans along x, centred on the origin.

    Returns:
        dict(br=..., rr=..., tethers=...): shapely geometry of the bridge
        metal, its two contacts, and the tethers (BR round each contact)
    """
    lib = gdstk.read_gds(path)
    cell = next((c for c in lib.cells if c.name == cell_name), None)
    if cell is None:
        raise ValueError(f"{path}: no cell named {cell_name}")
    scale = lib.unit / 1e-6
    shapes = {BR_LAYER: [], RR_LAYER: []}
    for p in cell.polygons:
        if p.datatype == 0 and p.layer in shapes:
            shapes[p.layer].append(Polygon(p.points * scale))
    br, rr = unary_union(shapes[BR_LAYER]), unary_union(shapes[RR_LAYER])
    if br.geom_type != "Polygon" or len(getattr(rr, "geoms", [])) != 2:
        raise ValueError(f"{path}: {cell_name} is not one bridge with two contacts")
    x0, y0, x1, y1 = br.bounds
    if x1 - x0 <= y1 - y0:
        raise ValueError(f"{path}: {cell_name} does not span along x")
    tethers = rr.buffer(RR_BR_ENCLOSURE_UM, join_style=2).intersection(br)
    return dict(br=br, rr=rr, tethers=tethers, name=cell_name)


def bridge_cell(name, bridge):
    """gdstk cell of the bridge, on QBR and QRR."""
    cell = gdstk.Cell(name)
    for geom, layer in ((bridge["br"], BR_LAYER), (bridge["rr"], RR_LAYER)):
        for g in getattr(geom, "geoms", [geom]):
            cell.add(gdstk.Polygon(list(g.exterior.coords)[:-1], layer=layer))
    return cell


def route_lines_um(design, route_names):
    """{route: [centreline]}: each route's trace as drawn, with its fillets."""
    table = design.qgeometry.tables["path"]
    out = {}
    for name in route_names:
        rows = table[(table["component"] == design.components[name].id)
                     & ~table["subtract"].astype(bool)]
        out[name] = [
            affinity.scale(fillet_path(r.geometry, float(r["fillet"])), 1e3, 1e3, origin=(0, 0))
            for _, r in rows.iterrows()
        ]
    return out


def drawn_metal_um(design):
    """Every metal shape drawn in the design (traces, pads, islands): the base
    metal that is not ground plane. Routes with their fillets."""
    shapes = []
    for table_name, table in design.qgeometry.tables.items():
        if table_name == "junction":
            continue
        for _, row in table.iterrows():
            if bool(row["subtract"]):
                continue
            geom = row.geometry
            if table_name == "path":
                radius = float(row["fillet"]) if "fillet" in row and row["fillet"] is not None else 0.0
                geom = fillet_path(geom, radius).buffer(row.width / 2, cap_style=2, join_style=2)
            shapes.append(geom)
    return affinity.scale(unary_union(shapes), 1e3, 1e3, origin=(0, 0))


def placed(bridge, x, y, rotation_deg):
    """The bridge's br, rr and tethers rotated about its centre, then moved to (x, y)."""
    return {k: affinity.translate(affinity.rotate(bridge[k], rotation_deg, origin=(0, 0)), x, y)
            for k in ("br", "rr", "tethers")}


def bridge_problems(shapes, ground_um, metal_um, keep_in):
    """SQP3.1 bridge rules one placed bridge breaks against the base metal
    (prepared shapely geometry). Spacing to other bridges is checked by
    place_bridges."""
    out = []
    if not ground_um.contains(shapes["rr"].buffer(RR_M1_ENCLOSURE_UM - _EPS, join_style=2)):
        out.append("RR.M1.E.1: contact not 1.5 um inside the ground plane")
    if not ground_um.contains(shapes["tethers"]):
        out.append("tether off the ground plane")
    if metal_um.contains(shapes["br"]):
        out.append("BR.O.1.DFM: bridge over nothing")
    if not keep_in.contains(shapes["br"]):
        out.append("BR.CE.E.1: bridge within 200 um of the chip edge")
    return out


def place_bridges(lines_um, bridge, m1_um, ground_um, chip_size_um, pitch_um,
                  shift_um=20.0, max_shifts=2):
    """Bridges across the straight runs of the routes.

    Args:
        lines_um: {route: [centreline]} (route_lines_um)
        bridge: load_bridge() result
        m1_um: base metal as written to the GDS
        ground_um: the ground plane: m1_um less every drawn metal shape
        chip_size_um: (width, height)
        pitch_um: one bridge per pitch_um of straight run, in the middle of
            its stretch
        shift_um, max_shifts: a bridge breaking a rule (often a meander's
            bridge against its neighbour row's) is tried this far along its
            run either way, up to max_shifts times

    Returns:
        ({route: [(x, y, rotation_deg)]}, {route: number dropped})
    """
    w, h = chip_size_um
    keep_in = box(-w / 2 + CHIP_EDGE_SPACE_UM, -h / 2 + CHIP_EDGE_SPACE_UM,
                  w / 2 - CHIP_EDGE_SPACE_UM, h / 2 - CHIP_EDGE_SPACE_UM)
    for g in (m1_um, ground_um, keep_in):
        shapely.prepare(g)
    _, by0, _, by1 = bridge["br"].bounds  # half its width along the run
    reach = math.hypot(*bridge["br"].bounds[2:]) * 2 + BR_SPACE_UM
    offsets = [0.0] + [s * k * shift_um for k in range(1, max_shifts + 1) for s in (1, -1)]
    centres, footprints = [], []
    sites, dropped = {}, {}
    for route, lines in lines_um.items():
        sites[route], dropped[route] = [], 0
        for line in lines:
            coords = np.asarray(line.simplify(0).coords)
            for (xa, ya), (xb, yb) in zip(coords[:-1], coords[1:]):
                length = math.hypot(xb - xa, yb - ya)
                if min(abs(xb - xa), abs(yb - ya)) > _EPS or length < pitch_um:
                    continue  # on a fillet, not axis-aligned, or too short
                ux, uy = (xb - xa) / length, (yb - ya) / length
                rotation = 90.0 if abs(ux) > abs(uy) else 0.0  # span across the run
                n = int(length // pitch_um)
                for k in range(n):
                    for off in offsets:
                        s = (k + 0.5) * length / n + off
                        if not by1 <= s <= length + by0:
                            continue
                        x, y = on_grid(xa + s * ux, M1_GRID_UM), on_grid(ya + s * uy, M1_GRID_UM)
                        shapes = placed(bridge, x, y, rotation)
                        if bridge_problems(shapes, ground_um, m1_um, keep_in):
                            continue
                        near = [footprints[i] for i, (cx, cy) in enumerate(centres)
                                if abs(cx - x) < reach and abs(cy - y) < reach]
                        if any(shapes["br"].distance(f) < BR_SPACE_UM - _EPS for f in near):
                            continue
                        centres.append((x, y))
                        footprints.append(shapes["br"])
                        sites[route].append((x, y, rotation))
                        break
                    else:
                        dropped[route] += 1
    return sites, dropped


def check_bridges(sites, bridge, m1_um, ground_um, chip_size_um):
    """Every placed bridge against the rules again, and against each other
    (BR.S.1). Returns a list of (route, (x, y), problem)."""
    w, h = chip_size_um
    keep_in = box(-w / 2 + CHIP_EDGE_SPACE_UM, -h / 2 + CHIP_EDGE_SPACE_UM,
                  w / 2 - CHIP_EDGE_SPACE_UM, h / 2 - CHIP_EDGE_SPACE_UM)
    out, all_br = [], []
    for route, route_sites in sites.items():
        for x, y, rot in route_sites:
            shapes = placed(bridge, x, y, rot)
            out += [(route, (x, y), p) for p in bridge_problems(shapes, ground_um, m1_um, keep_in)]
            all_br.append((route, (x, y), shapes["br"]))
    tree = shapely.STRtree([b for *_, b in all_br])
    for i, (route, xy, b) in enumerate(all_br):
        for j in tree.query(b.buffer(BR_SPACE_UM - _EPS)):
            if j > i:
                out.append((route, xy, f"BR.S.1: {all_br[j][2].distance(b):.2f} um from a bridge on {all_br[j][0]}"))
    return out
