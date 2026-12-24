import os
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import csv
from scipy.interpolate import RegularGridInterpolator



def write_scatter_interpolant(prefix, node_xy, tri_ids, data,HOR_type,VER_type, return_filenames=False,):
    """
        Write scattered interpolant geometry/connectivity and values files.

        Files written
        -------------
        {prefix}_scatter.dat
            Nnodes Ntri
            HOR_type VER_type
            node_xy
            tri_ids

        {prefix}_values.dat
            data

        Returns
        -------
        Optional tuple:
            spatial_filename, data_filename
        """

    prefix = Path(prefix)

    spatial_filename = prefix.with_name(prefix.name + "_scatter.dat")
    data_filename = prefix.with_name(prefix.name + "_values.dat")

    node_xy = np.asarray(node_xy, dtype=float)
    tri_ids = np.asarray(tri_ids, dtype=int)
    data = np.asarray(data)

    if node_xy.ndim != 2 or node_xy.shape[1] != 2:
        raise ValueError("node_xy must have shape (Nnodes, 2)")

    if tri_ids.ndim != 2 or tri_ids.shape[1] != 3:
        raise ValueError("tri_ids must have shape (Ntri, 3)")

    if data.ndim not in (1, 2):
        raise ValueError("data must be either 1D or 2D")

    Nnodes = node_xy.shape[0]
    Ntri = tri_ids.shape[0]

    with open(spatial_filename, "w") as f:
        f.write(f"{Nnodes} {Ntri}\n")
        f.write(f"{HOR_type} {VER_type}\n")

        np.savetxt(f, node_xy, fmt="%.10g")

        np.savetxt(f, tri_ids, fmt="%d")

    with open(data_filename, "w") as f:
        if data.ndim == 1:
            np.savetxt(f, data.reshape(-1, 1), fmt="%.10g")
        else:
            np.savetxt(f, data, fmt="%.10g")

    if return_filenames:
        return str(spatial_filename), str(data_filename)


def write_scatter_tri_interpolant(
    prefix,
    node_xy,
    tri,
    IDs,
    ELEV=None,
    data=None,
    HOR_type="LINEAR",
    VER_type="LINEAR",
    return_filenames=False,
):
    prefix = Path(prefix)

    scatter_filename = prefix.with_name(prefix.name + "_scatter_tri.dat")
    data_filename = prefix.with_name(prefix.name + "_scatter_data.dat")

    node_xy = np.asarray(node_xy, dtype=float)
    tri = np.asarray(tri, dtype=int)
    IDs = np.asarray(IDs, dtype=int)

    if node_xy.ndim != 2 or node_xy.shape[1] != 2:
        raise ValueError("node_xy must have shape (Nnodes, 2)")

    if tri.ndim != 2 or tri.shape[1] != 3:
        raise ValueError("tri must have shape (Ntri, 3)")

    n_nodes = node_xy.shape[0]
    n_tri = tri.shape[0]

    if IDs.ndim == 1:
        IDs = IDs.reshape(-1, 1)

    if IDs.shape[0] != n_nodes:
        raise ValueError("IDs must have the same number of rows as node_xy")

    if ELEV is not None:
        ELEV = np.asarray(ELEV, dtype=float)

        if ELEV.ndim == 1:
            ELEV = ELEV.reshape(-1, 1)

        if ELEV.shape[0] != n_nodes:
            raise ValueError("ELEV must have the same number of rows as node_xy")

        if IDs.shape[1] != ELEV.shape[1] + 1:
            raise ValueError("IDs must have one more column than ELEV")
    else:
        if IDs.shape[1] != 1:
            raise ValueError("If ELEV is None, IDs must have only one column")

    with open(scatter_filename, "w") as f:
        f.write(f"{n_nodes:d} {n_tri:d}\n")
        f.write(f"{HOR_type} {VER_type}\n")

        for i in range(n_nodes):
            row = [
                f"{node_xy[i, 0]:.12g}",
                f"{node_xy[i, 1]:.12g}",
            ]

            if ELEV is None:
                row.append(f"{IDs[i, 0]:d}")
            else:
                for j in range(ELEV.shape[1]):
                    row.append(f"{IDs[i, j]:d}")
                    row.append(f"{ELEV[i, j]:.12g}")

                row.append(f"{IDs[i, -1]:d}")

            f.write(" ".join(row) + "\n")

        for t in tri:
            f.write(f"{int(t[0])} {int(t[1])} {int(t[2])}\n")

    if data is not None:
        data = np.asarray(data, dtype=float)
        np.savetxt(data_filename, data, fmt="%.12g")

    if return_filenames:
        return str(scatter_filename.name), str(data_filename.name)

def write_interpolation_master(prefix, regions):
    """
       Write an interpolation master file describing one or more interpolation regions.

       Parameters
       ----------
       prefix : str or Path
           Output file prefix. The master file is written as:

               <prefix>_master.dat

       regions : list of dict
           List of interpolation region definitions. Each dictionary must contain:

           Type : str
               Interpolation type. Supported values depend on the interpolation
               framework (e.g. "CONST", "SCATTER", "GRIDDED").

           values_file : str
               File containing the interpolation values.

           Optional keys
           -------------

           spatial_file : str
               Spatial interpolation file. Required for non-CONST interpolants.

           ll_pnt : array_like, shape (2,)
               Lower-left corner [x, y] of a rectangular region.

           ur_pnt : array_like, shape (2,)
               Upper-right corner [x, y] of a rectangular region.

           region : array_like, shape (nv, 2)
               Polygon defining the interpolation region. Each row contains:

                   [x, y]

               Vertices should be ordered around the polygon perimeter
               (clockwise or counter-clockwise). The polygon does not need
               to be explicitly closed; the first and last vertices will be
               connected automatically.

       Region specification
       --------------------
       Each region can be defined in one of two ways:

       1. Bounding box region
          Provide both:

              ll_pnt = [xmin, ymin]
              ur_pnt = [xmax, ymax]

          In this case nv = 2 is written to the master file and the two
          corner coordinates are printed.

       2. Polygon region
          Provide:

              region = np.array([
                  [x1, y1],
                  [x2, y2],
                  ...
                  [xnv, ynv]
              ])

          In this case nv is the number of polygon vertices and all
          vertices are written to the master file.

       Notes
       -----
       For CONST interpolants the spatial file is ignored and a dummy
       filename is written to the master file.
       """

    prefix = Path(prefix)
    master_filename = prefix.with_name(prefix.name + "_master.dat")

    def _is_empty(x):
        return x is None or np.asarray(x).size == 0

    with open(master_filename, "w") as f:

        f.write(f"{len(regions)}\n")

        for item in regions:

            interp_type = item["Type"]
            spatial_file = item.get("spatial_file", "")
            values_file = item["values_file"]

            ll_pnt = item.get("ll_pnt", None)
            ur_pnt = item.get("ur_pnt", None)
            region = item.get("region", None)

            has_bbox = not _is_empty(ll_pnt) and not _is_empty(ur_pnt)

            # determine nv
            if has_bbox:
                nv = 2
            else:
                region = np.asarray(region, dtype=float)

                if region.ndim != 2 or region.shape[1] != 2:
                    raise ValueError("region must have shape (nv,2)")

                nv = region.shape[0]

            # print header line
            if interp_type.upper() == "CONST":
                f.write(f"{nv} {interp_type} {'dummy_file.dat'} {values_file}\n")
            else:
                f.write(f"{nv} {interp_type} {spatial_file} {values_file}\n")

            # print bbox or polygon
            if has_bbox:

                ll_pnt = np.asarray(ll_pnt, dtype=float).ravel()
                ur_pnt = np.asarray(ur_pnt, dtype=float).ravel()

                f.write(f"{ll_pnt[0]:.12g} {ll_pnt[1]:.12g}\n")
                f.write(f"{ur_pnt[0]:.12g} {ur_pnt[1]:.12g}\n")

            else:

                for x, y in region:
                    f.write(f"{x:.12g} {y:.12g}\n")

def split_prop_elev_matrix(A, split_output=False):
    """
    Input columns:
    [HK1, ELEV12, HK2, ELEV23, ..., HKn]

    Parameters
    ----------
    A : ndarray
        Input matrix.
    split_output : bool, default=False
        If False:
            returns (id_elev_mat, hk_linear_mat)

        If True:
            returns (id_mat, elev_mat, hk_linear_mat)

    Returns
    -------
    If split_output=False:
        id_elev_mat : ndarray
            [ID1, ELEV12, ID2, ELEV23, ..., IDn]
        hk_linear_mat : ndarray

    If split_output=True:
        id_mat : ndarray
            IDs only, shape (nrows, nlayers)
        elev_mat : ndarray
            Elevations only, shape (nrows, nlayers-1)
        hk_linear_mat : ndarray
    """

    A = np.asarray(A)

    if A.ndim != 2:
        raise ValueError("A must be 2D")

    if A.shape[1] % 2 == 0:
        raise ValueError(
            "A must have columns [HK1, ELEV12, HK2, ELEV23, ..., HKn]"
        )

    n_rows = A.shape[0]

    hk_cols = np.arange(0, A.shape[1], 2)
    elev_cols = np.arange(1, A.shape[1], 2)

    # HK values flattened layer-by-layer
    hk_linear_mat = A[:, hk_cols].T.ravel()

    # IDs:
    # layer 1 -> 0..n_rows-1
    # layer 2 -> n_rows..2*n_rows-1
    # ...
    id_mat = np.arange(len(hk_cols) * n_rows).reshape(len(hk_cols), n_rows).T

    if split_output:
        elev_mat = A[:, elev_cols]
        return id_mat, elev_mat, hk_linear_mat

    id_elev_mat = A.copy()
    id_elev_mat[:, hk_cols] = id_mat

    return id_elev_mat, hk_linear_mat

def write_const_interpolation(prefix, region, arr):
    """
    Write files for a spatially constant interpolation.

    The value is constant in space over the selected region, but `arr` may
    contain multiple time values.

    This writes:

        prefix.dat
        prefix_master.dat

    Parameters
    ----------
    prefix : str or Path
        Output file prefix.

    region : dict
        Dictionary defining exactly one region.

        Option 1: polygon region
            {
                "region": array-like of shape (N, 2)
            }

        Option 2: bounding box region
            {
                "ll_pnt": [xmin, ymin],
                "ur_pnt": [xmax, ymax]
            }

        The dictionary may contain both, but if `ll_pnt` and `ur_pnt`
        are provided, the bounding-box definition is used.

    arr : array-like
        Constant interpolation values. Can be scalar, 1D, or 2D.
        Written to `prefix.dat`.

    Returns
    -------
    tuple[str, str], optional
        `(master_filename, values_filename)` if return_filenames=True.
    """

    prefix = Path(prefix)

    values_filename = prefix.with_name(prefix.name + "_values.dat")

    arr = np.asarray(arr, dtype=float)
    np.savetxt(values_filename, np.atleast_2d(arr), fmt="%.12g")

    ll_pnt = region.get("ll_pnt", None)
    ur_pnt = region.get("ur_pnt", None)
    polygon = region.get("region", None)

    def _is_empty(x):
        return x is None or np.asarray(x).size == 0

    has_bbox = not _is_empty(ll_pnt) and not _is_empty(ur_pnt)
    has_polygon = not _is_empty(polygon)

    if not has_bbox and not has_polygon:
        raise ValueError(
            "region must define either ll_pnt/ur_pnt or a polygon using key 'region'"
        )

    if has_bbox:
        ll_pnt = np.asarray(ll_pnt, dtype=float).ravel()
        ur_pnt = np.asarray(ur_pnt, dtype=float).ravel()

        if ll_pnt.size != 2 or ur_pnt.size != 2:
            raise ValueError("ll_pnt and ur_pnt must each be [x, y]")

        master_region = {
            "region": None,
            "Type": "CONST",
            "spatial_file": "dummy_file.dat",
            "values_file": values_filename.name,
            "ll_pnt": ll_pnt,
            "ur_pnt": ur_pnt,
        }

    else:
        polygon = np.asarray(polygon, dtype=float)

        if polygon.ndim != 2 or polygon.shape[1] != 2:
            raise ValueError("region['region'] must have shape (N, 2)")

        if polygon.shape[0] <= 2:
            raise ValueError("polygon region must have more than 2 points")

        master_region = {
            "region": polygon,
            "Type": "CONST",
            "spatial_file": "dummy_file.dat",
            "values_file": values_filename.name,
            "ll_pnt": None,
            "ur_pnt": None,
        }

    write_interpolation_master( prefix,[master_region])


def write_npsat_mesh(filename, xy, ids, cw=False):
    """
    Write an NPSAT mesh file.

    Parameters
    ----------
    filename : str or Path
        Output file name.

    xy : ndarray
        Node coordinates with shape (n_xy, 2).

    ids : ndarray
        Element connectivity with shape (n_elem, 4).
        IDs are assumed to be zero-based.

    cw : bool, default=False
        If False, elements are written counter-clockwise.
        If True, elements are written clockwise.
    """

    xy = np.asarray(xy, dtype=float)
    ids = np.asarray(ids, dtype=int).copy()

    if xy.ndim != 2 or xy.shape[1] != 2:
        raise ValueError("xy must have shape (n_xy, 2).")

    if ids.ndim != 2 or ids.shape[1] != 4:
        raise ValueError("ids must have shape (n_elem, 4).")

    if ids.min() < 0 or ids.max() >= xy.shape[0]:
        raise ValueError("ids contain node indices outside the xy array.")

    # Coordinates of each element: shape (n_elem, 4, 2)
    elem_xy = xy[ids]

    # Signed polygon area using shoelace formula
    x = elem_xy[:, :, 0]
    y = elem_xy[:, :, 1]

    signed_area = 0.5 * np.sum(
        x * np.roll(y, -1, axis=1) -
        y * np.roll(x, -1, axis=1),
        axis=1
    )

    # signed_area > 0  => CCW
    # signed_area < 0  => CW
    is_ccw = signed_area > 0

    desired_ccw = not cw

    flip_mask = is_ccw != desired_ccw

    # Reverse node order where orientation is wrong
    ids[flip_mask, :] = ids[flip_mask, ::-1]

    n_xy = xy.shape[0]
    n_elem = ids.shape[0]

    filename = Path(filename)

    with open(filename, "w") as f:
        f.write(f"{n_xy} {n_elem}\n")
        np.savetxt(f, xy, fmt="%.2f")
        np.savetxt(f, ids, fmt="%d")

def read_npsat_mesh(filename):
    """
    Read an NPSAT mesh file.

    Parameters
    ----------
    filename : str or Path
        Input mesh file.

    Returns
    -------
    xy : ndarray
        Node coordinates with shape (n_xy, 2).

    ids : ndarray
        Element connectivity with shape (n_elem, 4).
        IDs are returned exactly as stored in the file.
    """

    with open(filename, "r") as f:

        # Header
        n_xy, n_elem = map(int, f.readline().split())

        # Coordinates
        xy = np.loadtxt(
            [next(f) for _ in range(n_xy)],
            dtype=float
        )

        # Connectivity
        ids = np.loadtxt(
            [next(f) for _ in range(n_elem)],
            dtype=int
        )

    xy = np.atleast_2d(xy)
    ids = np.atleast_2d(ids)

    if xy.shape != (n_xy, 2):
        raise ValueError(
            f"Expected coordinates shape ({n_xy}, 2), got {xy.shape}"
        )

    if ids.shape != (n_elem, 4):
        raise ValueError(
            f"Expected connectivity shape ({n_elem}, 4), got {ids.shape}"
        )

    return xy, ids


def _values_to_4d(Values):
    """
    Return Values as (ntime, nrow, ncol, nlay).
    """
    Values = np.asarray(Values)

    if Values.ndim == 2:
        # (nrow, ncol)
        return Values[np.newaxis, :, :, np.newaxis]

    if Values.ndim == 3:
        # (nrow, ncol, nlay)
        return Values[np.newaxis, :, :, :]

    if Values.ndim == 4:
        # (ntime, nrow, ncol, nlay)
        return Values

    raise ValueError(
        "Values must be 2D (nrow, ncol), "
        "3D (nrow, ncol, nlay), or "
        "4D (ntime, nrow, ncol, nlay)"
    )


def _ids_to_3d(IDs):
    """
    Return IDs as (nlay, nrow, ncol).
    """
    IDs = np.asarray(IDs)

    if IDs.ndim == 2:
        return IDs[np.newaxis, :, :]

    if IDs.ndim == 3:
        return IDs

    raise ValueError("IDs must be 2D (nrow, ncol) or 3D (nlay, nrow, ncol)")


def _elev_to_3d(Elev, nrow, ncol):
    """
    Return Elev as (nelev, nrow, ncol), or None.
    """
    elev_is_empty = Elev is None or np.asarray(Elev).size == 0

    if elev_is_empty:
        return None

    Elev = np.asarray(Elev)

    if Elev.ndim == 2:
        Elev_3d = Elev[np.newaxis, :, :]

    elif Elev.ndim == 3:
        # Accept either (nelev, nrow, ncol) or (nrow, ncol, nelev)
        if Elev.shape[1:] == (nrow, ncol):
            Elev_3d = Elev
        elif Elev.shape[:2] == (nrow, ncol):
            Elev_3d = np.moveaxis(Elev, 2, 0)
        else:
            raise ValueError(
                f"Elev shape {Elev.shape} is incompatible with "
                f"(nrow, ncol)=({nrow}, {ncol})"
            )

    else:
        raise ValueError("Elev must be None, empty, 2D, or 3D")

    if Elev_3d.shape[1:] != (nrow, ncol):
        raise ValueError(
            f"Elev grid shape {Elev_3d.shape[1:]} does not match "
            f"grid shape {(nrow, ncol)}"
        )

    return Elev_3d


def write_gridded_interpolant(prefix, IDs, Elev, grid, values,
                              return_filenames=False,
                              raster_order=True,):
    """
    Write gridded interpolant files:
      prefix_gridded_grid.dat
      prefix_gridded_data.dat

    IDs
        2D: (nrow, ncol)
        3D: (nlay, nrow, ncol)

    Elev
        None, empty, 2D, or 3D.
        3D may be either:
          (nelev, nrow, ncol)
        or:
          (nrow, ncol, nelev)

    values
        Usually 2D:
          (n_id, ntime)

        A 1D array is written as one column.
    """

    prefix = Path(prefix)

    grid_filename = prefix.with_name(prefix.name + "_gridded_grid.dat")
    data_filename = prefix.with_name(prefix.name + "_gridded_data.dat")

    IDs_3d = _ids_to_3d(IDs)

    nlay, nrow, ncol = IDs_3d.shape

    Elev_3d = _elev_to_3d(Elev, nrow, ncol)

    if raster_order:
        IDs_3d = IDs_3d[:, ::-1, :]
        if Elev_3d is not None:
            Elev_3d = Elev_3d[:, ::-1, :]

    values = np.asarray(values)

    if values.ndim == 1:
        values = values[:, np.newaxis]

    if values.ndim != 2:
        raise ValueError("values must be 1D or 2D, usually (n_id, ntime)")

    required_keys = ["xorig", "yorig", "dx", "dy"]
    for key in required_keys:
        if key not in grid:
            raise KeyError(f"grid dictionary is missing key: {key}")

    with open(grid_filename, "w") as f:
        f.write(f"{float(grid['xorig']):.6g} {ncol}\n")
        f.write(f"{float(grid['yorig']):.6g} {nrow}\n")
        f.write(f"{float(grid['dx']):.6g} {float(grid['dy']):.6g}\n")
        f.write(f"{nlay}\n")

        for ilay in range(nlay):
            np.savetxt(f, IDs_3d[ilay], fmt="%d")

            if Elev_3d is not None:
                elev_idx = min(ilay, Elev_3d.shape[0] - 1)
                np.savetxt(f, Elev_3d[elev_idx], fmt="%.12g")

    np.savetxt(data_filename, values, fmt="%.12g")

    if return_filenames:
        return str(grid_filename.name), str(data_filename.name)


def write_partitioned_gridded_interpolant(
    prefix,
    Values,
    Elev,
    xorig,
    yorig,
    dx,
    dy,
    NR,
    NC,
    return_filenames=False,
    zero_tol=0.0,
):
    """
    Write partitioned gridded interpolants, storing data only for nonzero cells.

    Values accepted shapes:
      (nrow, ncol)
      (nrow, ncol, nlay)
      (ntime, nrow, ncol, nlay)

    Internally treated as:
      (ntime, nrow, ncol, nlay)

    For each subregion:
      - inactive / zero cells receive ID = -1
      - active cells receive IDs 0, 1, ..., n_active-1
      - data file has only n_active rows
    """

    prefix = Path(prefix)
    master_filename = prefix.with_name(prefix.name + "_master.dat")

    Values_4d = _values_to_4d(Values)
    ntime, nrow, ncol, nlay = Values_4d.shape

    Elev_3d = _elev_to_3d(Elev, nrow, ncol)

    row_blocks = np.array_split(np.arange(nrow), NR)
    col_blocks = np.array_split(np.arange(ncol), NC)

    x_edges = xorig + np.arange(ncol + 1) * dx
    y_edges = yorig + np.arange(nrow + 1) * dy

    region_records = []
    master_lines = []

    for ir, rows in enumerate(row_blocks):
        for ic, cols in enumerate(col_blocks):

            r0, r1 = rows[0], rows[-1] + 1
            c0, c1 = cols[0], cols[-1] + 1

            sub_values = Values_4d[:, r0:r1, c0:c1, :]
            _, sub_nrow, sub_ncol, sub_nlay = sub_values.shape

            # Active if any timestep is nonzero for that row/col/layer
            active_rc_lay = np.any(
                np.isfinite(sub_values) & (np.abs(sub_values) > zero_tol),
                axis=0
            )  # shape: (sub_nrow, sub_ncol, sub_nlay)

            n_active = int(np.count_nonzero(active_rc_lay))

            # Skip completely zero subregions
            if n_active == 0:
                continue

            # IDs in row-col-layer layout first
            sub_ids_rc_lay = np.full(
                (sub_nrow, sub_ncol, sub_nlay),
                -1,
                dtype=int
            )

            sub_ids_rc_lay[active_rc_lay] = np.arange(n_active, dtype=int)

            # Convert to layer-row-col layout expected by write_gridded_interpolant
            sub_ids = np.moveaxis(sub_ids_rc_lay, 2, 0)

            # Data table: n_active x ntime
            # This ordering is consistent with active_rc_lay boolean indexing.
            sub_data = np.zeros((n_active, ntime), dtype=float)

            for itime in range(ntime):
                sub_data[:, itime] = sub_values[itime][active_rc_lay]


            if Elev_3d is None:
                sub_elev = None
            else:
                sub_elev = Elev_3d[:, r0:r1, c0:c1]

            sub_prefix = prefix.with_name(
                f"{prefix.name}_r{ir:03d}_c{ic:03d}"
            )

            sub_grid = {
                "xorig": xorig + c0 * dx,
                "yorig": yorig + (nrow - r1)*dy, #yorig + r0 * dy,
                "dx": dx,
                "dy": dy,
            }

            grid_file, data_file = write_gridded_interpolant(
                sub_prefix,
                sub_ids,
                sub_elev,
                sub_grid,
                sub_data,
                return_filenames=True,
                raster_order=True
            )

            xmin = min(x_edges[c0], x_edges[c1])
            xmax = max(x_edges[c0], x_edges[c1])
            ymin = yorig + (nrow - r1)*dy #min(y_edges[r0], y_edges[r1])
            ymax = yorig + (nrow - r0)*dy #max(y_edges[r0], y_edges[r1])

            master_lines.append(
                f"2 GRIDDED {grid_file} {data_file}\n"
                f"{xmin:.6f} {ymin:.6f}\n"
                f"{xmax:.6f} {ymax:.6f}\n"
            )

            region_records.append({
                "ir": ir,
                "ic": ic,
                "row_start": r0,
                "row_end": r1,
                "col_start": c0,
                "col_end": c1,
                "ntime": ntime,
                "nlay": sub_nlay,
                "n_active": n_active,
                "grid_file": grid_file,
                "data_file": data_file,
                "xmin": xmin,
                "ymin": ymin,
                "xmax": xmax,
                "ymax": ymax,
            })

    with open(master_filename, "w") as fmaster:
        fmaster.write(f"{len(master_lines)}\n")
        for line in master_lines:
            fmaster.write(line)

    if return_filenames:
        return str(master_filename.name), region_records


def calc_relative_layer_positions(elev, top_elev, direction="top2bot"):
    """
    Calculate relative vertical positions of intermediate layer elevations.

    Parameters
    ----------
    elev : (n_nodes, n_elev) array
        Elevation array. The last column is the bottom elevation.
    top_elev : (n_nodes,) array
        Top elevation.
    direction : {"top2bot", "bot2top"}, optional
        Defines the returned relative coordinate.

        "top2bot" (default):
            0 at top
            1 at bottom

        "bot2top":
            0 at bottom
            1 at top

    Returns
    -------
    vert_rel : np.ndarray
        Array with shape (n_nodes, n_elev-2).

    Notes
    -----
    If one or more intermediate elevations are above top_elev, those
    positions are redistributed evenly between top_elev and the first
    intermediate elevation below top_elev.
    """

    if direction not in ("top2bot", "bot2top"):
        raise ValueError("direction must be 'top2bot' or 'bot2top'")

    elev = np.asarray(elev, dtype=float)
    top_elev = np.asarray(top_elev, dtype=float)

    if elev.ndim != 2:
        raise ValueError("elev must be a 2D array with shape (n_nodes, n_elev)")

    n_nodes, n_elev = elev.shape

    if n_elev < 3:
        raise ValueError("elev must have at least 3 columns: top, intermediate, bottom")

    if top_elev.shape[0] != n_nodes:
        raise ValueError("top_elev must have length n_nodes")

    bot_elev = elev[:, -1]
    mid_elev = elev[:, 1:-1]

    vert_rel = np.full((n_nodes, n_elev - 2), np.nan, dtype=float)

    for i in range(n_nodes):

        top = top_elev[i]
        bot = bot_elev[i]
        mids = mid_elev[i, :].copy()

        den = top - bot

        if not np.isfinite(den) or den == 0:
            continue

        # Standard relative positions (0=top, 1=bottom)
        rel = (top - mids) / den

        # Find intermediates above the top elevation
        above = mids > top

        if np.any(above):

            below_idx = np.where(mids <= top)[0]

            if below_idx.size == 0:
                # All intermediate layers are above the top.
                rel = np.linspace(0.0, 1.0, n_elev)[1:-1]

            else:
                k = below_idx[0]

                rel_k = (top - mids[k]) / den

                # Redistribute layers above top evenly
                rel[:k] = np.linspace(0.0, rel_k, k + 2)[1:-1]

                # Remaining layers keep their geometric position
                rel[k:] = (top - mids[k:]) / den

        if direction == "bot2top":
            rel = 1.0 - rel[::-1]

        vert_rel[i, :] = rel

    return vert_rel

def quad_gdf_to_mesh(mesh_shp):
    """
    Convert a GeoDataFrame of quadrilateral polygons to NPSAT-style
    vertex and element arrays.

    Parameters
    ----------
    mesh_shp : geopandas.GeoDataFrame
        GeoDataFrame containing 2D quadrilateral Polygon geometries.

    Returns
    -------
    xy : ndarray, shape (n_vert, 2)
        Unique vertex coordinates [x, y].

    ids : ndarray, shape (n_elem, 4)
        Vertex indices for each quadrilateral. Each value indexes a
        row of `xy`.
    """

    vertex_map = {}
    vertices = []
    elements = []

    for geom in mesh_shp.geometry:

        # Polygon exterior repeats the first point at the end,
        # so discard the last coordinate.
        coords = list(geom.exterior.coords)[:-1]

        elem_ids = []

        for coord in coords:
            # Explicitly ignore Z if present
            xy_coord = (coord[0], coord[1])

            if xy_coord not in vertex_map:
                vertex_map[xy_coord] = len(vertices)
                vertices.append(xy_coord)

            elem_ids.append(vertex_map[xy_coord])

        elements.append(elem_ids)

    xy = np.asarray(vertices, dtype=float)
    ids = np.asarray(elements, dtype=int)

    return xy, ids


def read_partitioned_gridded_interpolant(filename, read_values=False, read_grid=False):
    """
    Read a partitioned gridded interpolant master file.

    Returns
    -------
    partitions : list of dict
        One dictionary per partition with keys:
            'Type'
            'grid_file'
            'value_file'
            'values'
            'grid'
            'coords'
    """

    base_dir = os.path.dirname(os.path.abspath(filename))

    partitions = []

    with open(filename, 'r') as f:

        # Number of partitions
        npartitions = int(f.readline().strip())

        for _ in range(npartitions):

            # Partition header
            parts = f.readline().strip().split()

            ncoords = int(parts[0])
            interp_type = parts[1]
            grid_file = parts[2]
            value_file = parts[3]

            # Coordinates
            coords = np.empty((ncoords, 2), dtype=float)

            for i in range(ncoords):
                coords[i, :] = list(map(float, f.readline().split()))

            # Read values if requested
            values = None
            if read_values:
                values = np.loadtxt(
                    os.path.join(base_dir, value_file)
                )

            # Read grid
            grid = None
            if read_grid:
                grid_filename = os.path.join(base_dir, grid_file)

                grid = read_gridded_interpolant_grid(grid_filename)


            partition = {
                'Type': interp_type,
                'grid_file': grid_file,
                'value_file': value_file,
                'values': values,
                'grid': grid,
                'coords': coords
            }

            partitions.append(partition)

    return partitions


def write_partitioned_master_file(partitions, filename, write_values=False):
    """
    Write a partitioned gridded interpolant master file.

    Parameters
    ----------
    partitions : list of dict
        List of partition dictionaries with keys:
            'Type'
            'grid_file'
            'value_file'
            'values'
            'grid'
            'coords'

    filename : str
        Output master filename.

    write_values : bool, optional
        If True, write each partition['values'] using np.savetxt()
        to partition['value_file'].

    Format
    ------
    npartitions
    ncoords Type grid_file value_file
    X Y
    X Y
    ...
    """

    base_dir = os.path.dirname(os.path.abspath(filename))

    with open(filename, 'w') as f:

        # Number of partitions
        f.write(f"{len(partitions)}\n")

        for part in partitions:

            coords = np.asarray(part['coords'])
            ncoords = coords.shape[0]

            # Partition header
            f.write(
                f"{ncoords} "
                f"{part['Type']} "
                f"{part['grid_file']} "
                f"{part['value_file']}\n"
            )

            # Coordinates
            for x, y in coords:
                f.write(f"{x:.6f} {y:.6f}\n")

            # Write value file if requested
            if write_values:
                value_filename = os.path.join(
                    base_dir,
                    part['value_file']
                )

                np.savetxt(
                    value_filename,
                    np.asarray(part['values'])
                )

def read_gridded_interpolant_grid(filename):
    """
    Read a gridded interpolant grid file.

    Format
    ------
    x nx
    y ny
    dx dy
    nlay
    <ny x nx array of row IDs>

    Negative grid IDs are allowed and can represent no-data cells.

    Returns
    -------
    grid : dict
        Dictionary with keys:
            'll_point' : [x, y]
            'nrow'     : ny
            'ncol'     : nx
            'nlay'     : nlay
            'cellsize' : [dx, dy]
            'grid_ids' : (ny, nx) integer numpy array
            'Elev'     : None
    """

    with open(filename, 'r') as f:

        # x-coordinate and number of columns
        line = f.readline().split()
        x = float(line[0])
        nx = int(line[1])

        # y-coordinate and number of rows
        line = f.readline().split()
        y = float(line[0])
        ny = int(line[1])

        # Cell dimensions
        line = f.readline().split()
        dx = float(line[0])
        dy = float(line[1])

        # Number of layers
        nlay = int(f.readline().strip())

        if nlay != 1:
            raise NotImplementedError(
                f"Only nlay == 1 is currently supported. "
                f"Grid has nlay = {nlay}."
            )

        # Grid IDs
        grid_ids = np.loadtxt(f, dtype=int, ndmin=2)

    # Make sure the array has the expected shape
    if grid_ids.shape != (ny, nx):
        raise ValueError(
            f"Grid size mismatch in '{filename}': "
            f"expected ({ny}, {nx}), got {grid_ids.shape}"
        )

    grid = {
        'll_point': [x, y],
        'nrow': ny,
        'ncol': nx,
        'nlay': nlay,
        'cellsize': [dx, dy],
        'grid_ids': grid_ids,
        'Elev': None
    }

    return grid

def read_npsat_urfs(prefix, nproc):
    """
    Read and merge NPSAT URF output files from multiple MPI ranks.

    Files are expected to be named:
        {prefix}_rank_0.dat
        {prefix}_rank_1.dat
        ...
        {prefix}_rank_{nproc-1}.dat

    Parameters
    ----------
    prefix : str
        File prefix, including path if necessary.
    nproc : int
        Number of MPI ranks.

    Returns
    -------
    pd.DataFrame
        Combined DataFrame containing data from all ranks.
        Leading/trailing whitespace is removed from column names.
    """
    dfs = []

    for rank in range(nproc):
        filename = f"{prefix}_rank_{rank}.dat"

        df = pd.read_csv(filename)

        # Remove leading/trailing whitespace from column names
        df.columns = df.columns.str.strip()

        dfs.append(df)

    return pd.concat(dfs, ignore_index=True)


def create_partitioned_gridded_interpolant(partitions):
    """
    Create a callable interpolator for partitioned gridded data.

    Parameters
    ----------
    partitions : list of dict
        Output from:

        read_partitioned_gridded_interpolant(
            ...,
            read_values=True,
            read_grid=True
        )

        Each partition must contain:
            'coords'
            'values'
            'grid'

        If coords has:
            2 rows  -> interpreted as a bounding box
            >2 rows -> interpreted as polygon vertices

    Returns
    -------
    interp : callable
        Usage:

            value = interp(x, y)

        x and y may be scalars or arrays.

        If values have shape:
            (nvalues,)     -> output follows shape of x/y
            (nvalues, nt)  -> output shape is x/y shape + (nt,)

        Points outside all partitions return NaN.
    """

    local_interpolants = []

    # =========================================================
    # Build local interpolants
    # =========================================================
    for ipart, part in enumerate(partitions):

        if part['grid'] is None:
            raise ValueError(
                f"Partition {ipart}: grid has not been loaded."
            )

        if part['values'] is None:
            raise ValueError(
                f"Partition {ipart}: values have not been loaded."
            )

        grid = part['grid']

        grid_ids = np.asarray(grid['grid_ids'])
        values = np.asarray(part['values'], dtype=float)
        coords = np.asarray(part['coords'], dtype=float)

        ny = grid['nrow']
        nx = grid['ncol']

        x0, y0 = grid['ll_point']
        dx, dy = grid['cellsize']

        # -----------------------------------------------------
        # Check grid dimensions
        # -----------------------------------------------------
        if grid_ids.shape != (ny, nx):
            raise ValueError(
                f"Partition {ipart}: grid_ids has shape "
                f"{grid_ids.shape}, expected ({ny}, {nx})."
            )

        # -----------------------------------------------------
        # Grid CELL CENTER coordinates
        #
        # ll_point is lower-left CORNER of the grid.
        # -----------------------------------------------------
        xgrid = x0 + (np.arange(nx) + 0.5) * dx
        ygrid = y0 + (np.arange(ny) + 0.5) * dy

        # -----------------------------------------------------
        # Make values consistently (nvalues, nt)
        # -----------------------------------------------------
        scalar_values = (values.ndim == 1)

        if scalar_values:
            values = values[:, None]

        if values.ndim != 2:
            raise ValueError(
                f"Partition {ipart}: values must be a 1-D or "
                f"2-D array. Got shape {values.shape}."
            )

        nt = values.shape[1]

        # -----------------------------------------------------
        # Convert grid IDs to actual gridded values
        #
        # grid_ids[i,j] gives row in values.
        # Negative IDs are no-data.
        # -----------------------------------------------------
        local_values = np.full(
            (ny, nx, nt),
            np.nan,
            dtype=float
        )

        valid = grid_ids >= 0

        if np.any(valid):

            max_id = grid_ids[valid].max()

            if max_id >= values.shape[0]:
                raise IndexError(
                    f"Partition {ipart}: maximum grid ID is "
                    f"{max_id}, but values contains only "
                    f"{values.shape[0]} rows."
                )

            local_values[valid, :] = values[grid_ids[valid], :]

        # -----------------------------------------------------
        # Local regular-grid interpolator
        #
        # fill_value=None allows extrapolation beyond the
        # outer cell centers. This is OK because partition
        # membership is checked BEFORE calling the interpolator.
        # -----------------------------------------------------
        local_interp = RegularGridInterpolator(
            (ygrid, xgrid),
            local_values,
            method='linear',
            bounds_error=False,
            fill_value=None
        )

        # =====================================================
        # Partition geometry
        # =====================================================

        ncoords = coords.shape[0]

        if ncoords < 2:
            raise ValueError(
                f"Partition {ipart}: at least 2 coordinates "
                f"are required."
            )

        # Always calculate bbox.
        # For polygons this is used as a fast preliminary test.
        xmin = coords[:, 0].min()
        xmax = coords[:, 0].max()
        ymin = coords[:, 1].min()
        ymax = coords[:, 1].max()

        if ncoords == 2:

            # Two coordinates define bbox
            geometry_type = 'bbox'
            polygon = None

        else:

            # More than two coordinates define polygon
            geometry_type = 'polygon'

            # Path automatically closes the polygon
            polygon = Path(coords, closed=True)

        local_interpolants.append({
            'interp': local_interp,
            'geometry_type': geometry_type,
            'bbox': (xmin, xmax, ymin, ymax),
            'polygon': polygon,
            'scalar_values': scalar_values,
            'nt': nt
        })

    # =========================================================
    # Check output dimensions are consistent
    # =========================================================
    if len(local_interpolants) == 0:
        raise ValueError("No partitions were provided.")

    nt = local_interpolants[0]['nt']
    scalar_output = local_interpolants[0]['scalar_values']

    for ipart, local in enumerate(local_interpolants):

        if local['nt'] != nt:
            raise ValueError(
                f"Partition {ipart}: number of values per grid "
                f"cell ({local['nt']}) differs from the first "
                f"partition ({nt})."
            )

        if local['scalar_values'] != scalar_output:
            raise ValueError(
                "All partitions must use the same value dimensions."
            )

    # =========================================================
    # Global interpolation function
    # =========================================================
    def interp(x, y):

        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)

        # Broadcast x/y if necessary
        x, y = np.broadcast_arrays(x, y)

        input_shape = x.shape

        xf = x.ravel()
        yf = y.ravel()

        npoints = xf.size

        result = np.full(
            (npoints, nt),
            np.nan,
            dtype=float
        )

        # Track points already assigned to a partition
        assigned = np.zeros(npoints, dtype=bool)

        # =====================================================
        # Search partitions
        # =====================================================
        for local in local_interpolants:

            xmin, xmax, ymin, ymax = local['bbox']

            # -------------------------------------------------
            # Fast bbox test first
            # -------------------------------------------------
            bbox_mask = (
                (~assigned) &
                (xf >= xmin) &
                (xf <= xmax) &
                (yf >= ymin) &
                (yf <= ymax)
            )

            if not np.any(bbox_mask):
                continue

            # -------------------------------------------------
            # BBOX partition
            # -------------------------------------------------
            if local['geometry_type'] == 'bbox':

                mask = bbox_mask

            # -------------------------------------------------
            # POLYGON partition
            # -------------------------------------------------
            else:

                candidate_idx = np.where(bbox_mask)[0]

                candidate_points = np.column_stack([
                    xf[candidate_idx],
                    yf[candidate_idx]
                ])

                inside = local['polygon'].contains_points(
                    candidate_points,
                    radius=1e-10
                )

                mask = np.zeros(npoints, dtype=bool)
                mask[candidate_idx[inside]] = True

            if not np.any(mask):
                continue

            # -------------------------------------------------
            # Interpolate ONLY points belonging to partition
            #
            # RegularGridInterpolator expects (y, x)
            # because local_values is indexed [row, col].
            # -------------------------------------------------
            pts = np.column_stack([
                yf[mask],
                xf[mask]
            ])

            result[mask, :] = local['interp'](pts)

            assigned[mask] = True

        # =====================================================
        # Restore original input dimensions
        # =====================================================
        result = result.reshape(input_shape + (nt,))

        # Scalar value file:
        # (..., 1) -> (...)
        if scalar_output:
            result = result[..., 0]

        # Python scalar for scalar x,y + scalar field
        if result.ndim == 0:
            return result.item()

        return result

    return interp


def remove_nodes_from_projected_parts(
    projected_parts,
    nodes_to_remove,
):
    """
    Remove selected nodes from projected boundary parts and
    split the remaining continuous sections.

    Parameters
    ----------
    projected_parts : list of dict
        Output of project_boundary_parts_to_npsat().

    nodes_to_remove : dict
        {part_id: [node_id1, node_id2, ...]}
        Part IDs are 1-based, matching Plotly hover.

    Returns
    -------
    new_parts : list of dict
        Updated boundary parts, excluding sections with
        fewer than two nodes.

        Additional dictionary fields:
            original_part_id
            subpart_id
    """

    new_parts = []

    for part_idx, part in enumerate(projected_parts):

        original_part_id = part_idx + 1

        nodes = part["nodes"].reset_index(drop=True)
        lines = part["lines"].reset_index(drop=True)

        remove_ids = set(
            nodes_to_remove.get(original_part_id, [])
        )

        node_ids = nodes["ID"].to_numpy()

        keep = ~np.isin(node_ids, list(remove_ids))

        n = len(nodes)

        if n == 0:
            continue

        # A fully closed boundary has n edges for n nodes.
        # An ordinary open part has n-1 edges.
        is_closed = len(lines) == n

        # For a closed part, rotate the sequence so that it
        # begins immediately after a removed node.
        # This converts the surviving runs into open sections.
        if is_closed and not keep.all():

            first_removed = np.flatnonzero(~keep)[0]
            start = (first_removed + 1) % n

            order = np.r_[
                np.arange(start, n),
                np.arange(0, start)
            ]

            nodes = nodes.iloc[order].reset_index(drop=True)
            node_ids = nodes["ID"].to_numpy()
            keep = ~np.isin(node_ids, list(remove_ids))

            # Match original lines to their starting node
            line_starts = lines["nd_loc0"].to_numpy()
            node_local_ids = nodes["local_id"].to_numpy()

            line_lookup = {
                int(v): i
                for i, v in enumerate(line_starts)
            }

            line_order = [
                line_lookup[int(v)]
                for v in node_local_ids
            ]

            lines = lines.iloc[line_order].reset_index(drop=True)

            is_closed = False

        # ---------------------------------------------------
        # Identify consecutive runs of surviving nodes
        # ---------------------------------------------------
        padded = np.r_[False, keep, False]

        starts = np.flatnonzero(
            ~padded[:-1] & padded[1:]
        )

        ends = np.flatnonzero(
            padded[:-1] & ~padded[1:]
        )

        subpart_id = 0

        for start, end in zip(starts, ends):

            # end is exclusive
            if end - start < 2:
                continue

            sub_nodes = (
                nodes.iloc[start:end]
                .copy()
                .reset_index(drop=True)
            )

            # Each consecutive pair of surviving nodes
            # corresponds to one original boundary edge.
            sub_lines = (
                lines.iloc[start:end - 1]
                .copy()
                .reset_index(drop=True)
            )

            if len(sub_lines) != len(sub_nodes) - 1:
                raise ValueError(
                    "Node/edge topology mismatch."
                )

            lengths = sub_lines["length"].to_numpy(
                dtype=float
            )

            # Cumulative distance from start of subpart
            sub_nodes["part_distance"] = np.r_[
                0.0,
                np.cumsum(lengths)
            ]

            sub_lines["part_distance"] = np.r_[
                0.0,
                np.cumsum(lengths[:-1])
            ]

            total_length = float(lengths.sum())

            subpart_id += 1

            new_part = part.copy()

            new_part.update({
                "nodes": sub_nodes,
                "lines": sub_lines,
                "length": total_length,
                "length_km": total_length / 1000.0,
                "n_nodes": len(sub_nodes),
                "n_segments": len(sub_lines),
                "original_part_id": original_part_id,
                "subpart_id": subpart_id,
            })

            new_parts.append(new_part)

    return new_parts

def write_npsat_dirichlet_parts(
    final_parts,
    final_heads,
    final_elev,
    output_dir,
    model_name,
    bbox_margin=1.0,
    horizontal_interp="LINEAR",
    vertical_interp="NEAREST",
    dry_run=False,
    validate=True,
):
    """
    Write NPSAT Dirichlet BC files using LATERAL_POLYLINE.

    Creates
    -------
    <model_name>_dirichlet.dat

    For each part:
        <model_name>_BND_<total>_<part>_master.dat
        <model_name>_BND_<total>_<part>_pline.dat
        <model_name>_BND_<total>_<part>_head_values.dat

    Parameters
    ----------
    final_parts : list of dict
        Reconstructed NPSAT boundary parts.
        Each part contains nodes with X, Y, row_id.

    final_heads : ndarray (N, 4)
        Four layer-specific heads, in meters.

    final_elev : ndarray (N, 3)
        Three interlayer elevations, in meters:
            BOT_L1, BOT_L2, BOT_L3

    output_dir : str or Path
        Directory for output files.

    model_name : str
        Model filename prefix.

    bbox_margin : float
        XY bounding-box margin in meters.

    horizontal_interp : str
        LINEAR or NEAREST.

    vertical_interp : str
        LINEAR or NEAREST.

    dry_run : bool
        If True, validate and print filenames without writing.

    validate : bool
        If True, read back written files and verify dimensions.

    Returns
    -------
    Path
        Main Dirichlet boundary file.
    """

    # -------------------------------------------------------
    # 1. Validate input arrays
    # -------------------------------------------------------
    final_heads = np.asarray(final_heads, dtype=float)
    final_elev = np.asarray(final_elev, dtype=float)

    if final_heads.ndim != 2 or final_heads.shape[1] != 4:
        raise ValueError(
            "final_heads must have shape (N, 4)."
        )

    if final_elev.shape != (final_heads.shape[0], 3):
        raise ValueError(
            "final_elev must have shape (N, 3)."
        )

    if not np.isfinite(final_heads).all():
        raise ValueError("final_heads contains NaN or Inf.")

    if not np.isfinite(final_elev).all():
        raise ValueError("final_elev contains NaN or Inf.")

    if horizontal_interp not in ("LINEAR", "NEAREST"):
        raise ValueError("Invalid horizontal interpolation.")

    if vertical_interp not in ("LINEAR", "NEAREST"):
        raise ValueError("Invalid vertical interpolation.")

    if bbox_margin <= 0:
        raise ValueError("bbox_margin must be positive.")

    n_parts = len(final_parts)

    if n_parts == 0:
        raise ValueError("No boundary parts provided.")

    nlay = final_heads.shape[1]
    n_interfaces = nlay - 1

    output_dir = Path(output_dir)

    if not dry_run:
        output_dir.mkdir(parents=True, exist_ok=True)

    # -------------------------------------------------------
    # 2. Helper functions
    # -------------------------------------------------------
    def format_bbox(xy):

        xmin, ymin = xy.min(axis=0) - bbox_margin
        xmax, ymax = xy.max(axis=0) + bbox_margin

        return (
            f"{xmin:.10f} {ymin:.10f}\n"
            f"{xmax:.10f} {ymax:.10f}\n"
        )

    def write_file(path, text):

        if dry_run:
            print(path.name)
        else:
            path.write_text(text, encoding="utf-8")

    # -------------------------------------------------------
    # 3. Global Dirichlet file
    # -------------------------------------------------------
    dirichlet_file = (
        output_dir / f"{model_name}_dirichlet.dat"
    )

    global_entries = []
    total_nodes = 0

    # -------------------------------------------------------
    # 4. Loop over reconstructed parts
    # -------------------------------------------------------
    for ipart, part in enumerate(final_parts, start=1):

        nodes = part["nodes"]

        n_points = len(nodes)

        if n_points < 2:
            raise ValueError(
                f"Part {ipart} has fewer than 2 nodes."
            )

        # Preserve reconstructed node ordering
        row_ids = nodes["row_id"].to_numpy(dtype=int)

        xy = nodes[["X", "Y"]].to_numpy(dtype=float)

        if not np.isfinite(xy).all():
            raise ValueError(
                f"Part {ipart} contains invalid coordinates."
            )

        if np.any(row_ids < 0) or np.any(
            row_ids >= final_heads.shape[0]
        ):
            raise ValueError(
                f"Part {ipart} contains invalid row_id."
            )

        if len(np.unique(row_ids)) != n_points:
            raise ValueError(
                f"Part {ipart} contains duplicate row_id."
            )

        # Extract corresponding data
        heads = final_heads[row_ids, :]
        elev = final_elev[row_ids, :]

        # Check interface ordering:
        # BOT_L1 >= BOT_L2 >= BOT_L3
        invalid_elev = np.any(
            np.diff(elev, axis=1) > 1e-6,
            axis=1
        )

        if np.any(invalid_elev):
            raise ValueError(
                f"Part {ipart}: "
                f"{invalid_elev.sum()} nodes have "
                "incorrect vertical interface ordering."
            )

        # Check consecutive coordinates
        segment_lengths = np.linalg.norm(
            np.diff(xy, axis=0),
            axis=1
        )

        if np.any(segment_lengths <= 1e-8):
            raise ValueError(
                f"Part {ipart} contains zero-length segments."
            )

        # ---------------------------------------------------
        # Filenames
        # ---------------------------------------------------
        part_name = (
            f"{model_name}_BND_"
            f"{n_parts:03d}_{ipart:03d}"
        )

        master_name = f"{part_name}_master.dat"
        pline_name = f"{part_name}_pline.dat"
        head_name = f"{part_name}_head_values.dat"

        master_file = output_dir / master_name
        pline_file = output_dir / pline_name
        head_file = output_dir / head_name

        bbox = format_bbox(xy)

        # ---------------------------------------------------
        # A. Write master file
        # ---------------------------------------------------
        master_text = (
            "1\n"
            f"2 LATERAL_POLYLINE "
            f"{pline_name} {head_name}\n"
            f"{bbox}"
        )

        write_file(master_file, master_text)

        # ---------------------------------------------------
        # B. Write polyline geometry and elevations
        # ---------------------------------------------------
        pline_lines = [
            f"{n_points} {nlay}",
            f"{horizontal_interp} {vertical_interp}",
        ]

        # XY coordinates
        for x, y in xy:
            pline_lines.append(
                f"{x:.10f} {y:.10f}"
            )

        # IDs and interlayer elevations
        #
        # Layout:
        # IDs_L1
        # BOT_L1
        # IDs_L2
        # BOT_L2
        # IDs_L3
        # BOT_L3
        # IDs_L4

        for ilay in range(nlay):

            # Local row IDs into this part's head-values file
            ids = np.arange(
                ilay * n_points,
                (ilay + 1) * n_points,
                dtype=int
            )

            pline_lines.append(
                " ".join(str(v) for v in ids)
            )

            if ilay < n_interfaces:

                pline_lines.append(
                    " ".join(
                        f"{z:.10f}"
                        for z in elev[:, ilay]
                    )
                )

        pline_text = "\n".join(pline_lines) + "\n"

        write_file(pline_file, pline_text)

        # ---------------------------------------------------
        # C. Write steady-state head values
        # ---------------------------------------------------
        # Layer-major ordering:
        #
        # L1: nodes 0 ... n-1
        # L2: nodes 0 ... n-1
        # L3: nodes 0 ... n-1
        # L4: nodes 0 ... n-1
        #
        # One column, no header.

        head_values = heads.T.reshape(-1)

        head_text = "".join(
            f"{h:.10f}\n"
            for h in head_values
        )

        write_file(head_file, head_text)

        # ---------------------------------------------------
        # D. Add entry to global Dirichlet file
        # ---------------------------------------------------
        global_entries.append(
            f"EDGE 2 {master_name}\n"
            f"{bbox}"
        )

        total_nodes += n_points

        # ---------------------------------------------------
        # E. Validate written files
        # ---------------------------------------------------
        if validate and not dry_run:

            # Validate geometry file using the exact
            # token consumption pattern of the C++ reader.
            tokens = pline_file.read_text(
                encoding="utf-8"
            ).split()

            pos = 0

            def take(n):
                nonlocal pos

                values = tokens[pos:pos + n]

                if len(values) != n:
                    raise ValueError(
                        f"Unexpected EOF in {pline_name}."
                    )

                pos += n
                return values

            np_file, nl_file = map(int, take(2))

            assert np_file == n_points
            assert nl_file == nlay

            hor, ver = take(2)

            assert hor == horizontal_interp
            assert ver == vertical_interp

            xy_read = np.asarray(
                take(2 * n_points),
                dtype=float
            ).reshape(n_points, 2)

            assert np.allclose(
                xy_read, xy,
                atol=1e-8,
                rtol=0
            )

            for ilay in range(nlay):

                ids_read = np.asarray(
                    take(n_points),
                    dtype=int
                )

                expected_ids = np.arange(
                    ilay * n_points,
                    (ilay + 1) * n_points
                )

                assert np.array_equal(
                    ids_read, expected_ids
                )

                if ilay < n_interfaces:

                    z_read = np.asarray(
                        take(n_points),
                        dtype=float
                    )

                    assert np.allclose(
                        z_read,
                        elev[:, ilay],
                        atol=1e-8,
                        rtol=0
                    )

            # Ensure no unexpected extra values
            if pos != len(tokens):
                raise ValueError(
                    f"Unexpected extra values in {pline_name}."
                )

            # Validate head-values file
            h_read = np.loadtxt(
                head_file,
                dtype=float,
                ndmin=2
            )

            if h_read.shape != (n_points * nlay, 1):
                raise ValueError(
                    f"Invalid head array shape in {head_name}: "
                    f"{h_read.shape}"
                )

            if not np.allclose(
                h_read[:, 0],
                head_values,
                atol=1e-8,
                rtol=0
            ):
                raise ValueError(
                    f"Head values mismatch in {head_name}."
                )

    # -------------------------------------------------------
    # 5. Write main Dirichlet file
    # -------------------------------------------------------
    global_text = (
        f"{n_parts}\n"
        + "".join(global_entries)
    )

    write_file(dirichlet_file, global_text)

    # -------------------------------------------------------
    # 6. Summary
    # -------------------------------------------------------
    print("\nNPSAT Dirichlet BC files")
    print("-" * 45)
    print(f"Boundary parts       : {n_parts}")
    print(f"Polyline nodes       : {total_nodes}")
    print(f"Vertical layers      : {nlay}")
    print(f"Head values          : {total_nodes * nlay}")
    print(f"Total files          : {1 + 3 * n_parts}")
    print(f"Horizontal interp.   : {horizontal_interp}")
    print(f"Vertical interp.     : {vertical_interp}")
    print(f"Output directory     : {output_dir}")
    print(f"Validation           : {validate}")
    print("-" * 45)

    return dirichlet_file


def read_scatter_interpolant(tri_file, data_file):
    """Read NPSAT scattered interpolation geometry and values."""
    tri_file = Path(tri_file).expanduser()
    data_file = Path(data_file).expanduser()

    with tri_file.open(encoding="utf-8") as stream:
        n_nodes, n_tri = map(int, stream.readline().split())
        hor_type, ver_type = stream.readline().split()

        if n_nodes < 0 or n_tri < 0:
            raise ValueError(f"{tri_file}: node and triangle counts must be nonnegative")

        node_rows = [stream.readline().split() for _ in range(n_nodes)]
        tri_rows = [stream.readline().split() for _ in range(n_tri)]

    # Node layouts are X Y and X Y ID [ELEV ID ...].
    n_cols = len(node_rows[0]) if node_rows else 2
    if n_cols != 2 and (n_cols < 3 or n_cols % 2 == 0):
        raise ValueError(f"{tri_file}: invalid node column layout")
    if any(len(row) != n_cols for row in node_rows):
        raise ValueError(f"{tri_file}: inconsistent or missing node rows")
    if any(len(row) != 3 for row in tri_rows):
        raise ValueError(f"{tri_file}: expected three indices per triangle")

    node_xy = np.array([row[:2] for row in node_rows], dtype=float).reshape(-1, 2)
    tri = np.array(tri_rows, dtype=np.int64).reshape(-1, 3)

    ids = None
    elev = None
    if n_cols >= 3:
        ids = np.array([row[2::2] for row in node_rows], dtype=np.int64)
    if n_cols >= 5:
        elev = np.array([row[3::2] for row in node_rows], dtype=float)

    return {
        "node_xy": node_xy,
        "tri": tri,
        "IDs": ids,
        "ELEV": elev,
        "HOR_type": hor_type,
        "VER_type": ver_type,
        "data": np.loadtxt(data_file, dtype=float, ndmin=2),
    }


def read_wellboreflow_csv(filename):
    """Read well summaries and their variable-length segment records."""
    well_columns = ["well_id", "Eid", "Qtot", "n_segments", "F_top", "-Qtot", "diff"]
    segment_columns = ["ze_0", "Qe_0", "Qwbf_0"]

    well_records = []
    segment_dfs = []

    with open(filename, newline="", encoding="utf-8-sig") as file:
        reader = csv.reader(file)
        next(reader, None)  # Skip the header.

        for row in reader:
            line_number = reader.line_num
            row = [value.strip() for value in row]
            if not any(row):
                continue

            # Allow a trailing comma after the final value.
            if row[-1] == "":
                row.pop()

            if len(row) < len(well_columns):
                raise ValueError(f"Line {line_number}: incomplete well fields.")

            well_id, eid, qtot, n_segments_text, f_top, neg_qtot, diff = row[:7]

            try:
                n_segments = int(n_segments_text)
            except ValueError as exc:
                raise ValueError(
                    f"Line {line_number}: invalid n_segments {n_segments_text!r}."
                ) from exc

            if n_segments < 0:
                raise ValueError(f"Line {line_number}: n_segments must be nonnegative.")

            segment_values = row[7:]
            expected = 3 * n_segments
            if len(segment_values) != expected:
                raise ValueError(
                    f"Line {line_number}, well {well_id!r}: expected {expected} "
                    f"segment values for {n_segments} segments, got {len(segment_values)}."
                )

            try:
                well_record = (
                    well_id,
                    int(eid),
                    float(qtot),
                    n_segments,
                    float(f_top),
                    float(neg_qtot),
                    float(diff),
                )
                segments = [
                    tuple(float(value) for value in segment_values[i:i + 3])
                    for i in range(0, expected, 3)
                ]
            except ValueError as exc:
                raise ValueError(
                    f"Line {line_number}, well {well_id!r}: invalid numeric value."
                ) from exc

            well_records.append(well_record)
            segment_dfs.append(
                pd.DataFrame(segments, columns=segment_columns, dtype=float)
            )

    well_df = pd.DataFrame(well_records, columns=well_columns)
    return well_df, segment_dfs


def read_transient_wellbore_flow(prefix, n_steps, n_ranks):
    """Read NPSAT wellbore-flow output across steps and MPI ranks.

    Step and rank numbering start at zero. The prefix can include a
    directory, for example "outputs/test01_tr".
    """
    if n_steps < 0:
        raise ValueError("n_steps must be nonnegative.")
    if n_ranks < 1:
        raise ValueError("n_ranks must be at least 1.")

    steps = []

    for step in range(n_steps):
        rank_well_dfs = []
        segment_dfs = []

        for rank in range(n_ranks):
            filename = Path(f"{prefix}_wellboreflow_rank_{rank:04d}_step_{step:03d}.csv")

            if not filename.is_file():
                raise FileNotFoundError(
                    f"Missing wellbore-flow output for step {step}, "
                    f"rank {rank}: {filename}"
                )

            rank_well_df, rank_segment_dfs = read_wellboreflow_csv(filename)

            rank_well_dfs.append(rank_well_df.assign(rank=rank))
            segment_dfs.extend(rank_segment_dfs)

        steps.append({
            "step": step,
            "well_df": pd.concat(rank_well_dfs, ignore_index=True),
            "segment_dfs": segment_dfs,
        })

    return steps


def detect_wbf(
    streamlines,
    wells,
    *,
    well_radius=20.0,
    xy_tol=0.5,
    min_dz=1.0,
    max_xy_to_z=0.05,
):
    """Return Eid, Sid, wbf, and wbf_Eid using the input row order.

    streamlines columns: Eid, Sid, x, y, z
    wells columns: Eid, x, y, top, bottom
    """
    keys = ["Eid", "Sid"]
    coords = ["x", "y", "z"]

    points = streamlines[keys + coords].copy()
    points[coords] = points[coords].astype(float)
    wells = wells.sort_values("Eid", kind="stable").reset_index(drop=True)

    end = points[coords].to_numpy()
    start = points.groupby(keys, sort=False)[coords].shift().to_numpy()
    dxy = np.hypot(end[:, 0] - start[:, 0], end[:, 1] - start[:, 1])
    dz = np.abs(end[:, 2] - start[:, 2])
    candidates = np.flatnonzero(
        (dxy <= xy_tol) & (dz >= min_dz) & (dxy <= max_xy_to_z * dz)
    )

    a, b = start[candidates], end[candidates]
    z_low = np.minimum(a[:, 2], b[:, 2])
    z_high = np.maximum(a[:, 2], b[:, 2])
    best_distance = np.full(len(candidates), np.inf)
    best_well = np.full(len(candidates), -1, dtype=int)

    geometry = wells[["x", "y", "top", "bottom"]].to_numpy(dtype=float)
    for i, (wx, wy, top, bottom) in enumerate(geometry):
        overlap = np.minimum(z_high, top) - np.maximum(z_low, bottom)
        distance = np.maximum(
            np.hypot(a[:, 0] - wx, a[:, 1] - wy),
            np.hypot(b[:, 0] - wx, b[:, 1] - wy),
        )
        better = (
            (overlap >= min_dz)
            & (distance <= well_radius)
            & (distance < best_distance)
        )
        best_distance[better] = distance[better]
        best_well[better] = i

    matched = best_well >= 0
    matches = points.iloc[candidates[matched]][keys].reset_index(drop=True)
    matches["wbf_Eid"] = (
        wells["Eid"].iloc[best_well[matched]].reset_index(drop=True).convert_dtypes()
    )
    first_match = matches.drop_duplicates(keys, keep="first")

    result = points[keys].drop_duplicates().merge(first_match, on=keys, how="left")
    result["wbf"] = result["wbf_Eid"].notna()
    return result[["Eid", "Sid", "wbf", "wbf_Eid"]]


def wbf_flow_percentage(wbf_df, urf_df):
    """Return one row per well in urf_df, with Eid and wbf_prc."""
    keys = ["Eid", "Sid"]
    df = urf_df[keys + ["v_cds"]].merge(
        wbf_df[keys + ["wbf"]],
        on=keys,
        how="left",
        validate="one_to_one",
    )

    has_wbf_data = df["Eid"].isin(wbf_df["Eid"])
    missing = has_wbf_data & df["wbf"].isna()
    if missing.any():
        raise ValueError(f"{missing.sum()} streamlines have no flag in wells with WBF data")

    df["v_cds"] = df["v_cds"].astype(float)
    weights = df["v_cds"].to_numpy()
    if not np.isfinite(weights).all() or (weights < 0).any():
        raise ValueError("v_cds must contain finite, nonnegative weights")

    df["wbf_weight"] = df["v_cds"].where(df["wbf"].eq(True), 0.0)
    totals = df.groupby("Eid", as_index=False)[["v_cds", "wbf_weight"]].sum()
    totals["wbf_prc"] = 100 * totals["wbf_weight"] / totals["v_cds"].where(
        totals["v_cds"] > 0
    )
    totals.loc[~totals["Eid"].isin(wbf_df["Eid"]), "wbf_prc"] = 0.0

    return totals[["Eid", "wbf_prc"]]

def reconstruct_raster_from_partitioned_gridded_interpolant(
    master_file,
    reference_raster,
    period=0,
    fill_value=0.0,
    return_stats=False,
    show_progress=False,
    alignment_tol=1e-5,
):
    """
    Reconstruct a two-dimensional raster from an NPSAT partitioned
    gridded interpolant using the geometry of a reference raster.

    The function reads the partitioned interpolant master file,
    retrieves the corresponding grid IDs and values, and assembles
    the individual partitions into a single raster.

    The reconstructed raster follows the standard raster convention
    where row zero corresponds to the northernmost row.

    Only single-layer gridded interpolants are supported. Both
    steady-state and transient value files are supported through
    the period argument.

    No unit conversion is performed.

    Parameters
    ----------
    master_file : str or pathlib.Path
        Path to the NPSAT partitioned gridded interpolant master
        file.

    reference_raster : str or pathlib.Path
        Path to a georeferenced raster defining the dimensions,
        spatial extent, and cell resolution of the output raster.
        Only the raster geometry is used.

    period : int, optional
        Zero-based column index of the values to reconstruct.
        Use 0 for steady-state datasets.
        Default is 0.

    fill_value : float, optional
        Value assigned to raster cells without an active NPSAT
        grid ID. Use np.nan to distinguish inactive cells from
        cells with zero values.
        Default is 0.0.

    return_stats : bool, optional
        If True, also return a DataFrame containing statistics
        for each partition.
        Default is False.

    show_progress : bool, optional
        If True, print information while reading each partition.
        Default is False.

    alignment_tol : float, optional
        Maximum allowable spatial alignment error expressed as
        a fraction of the reference raster cell size.
        Default is 1e-5.

    Returns
    -------
    raster : numpy.ndarray
        Two-dimensional array of shape (nrow, ncol) containing
        the reconstructed values in their original units.

    active_mask : numpy.ndarray of bool
        Two-dimensional Boolean array of shape (nrow, ncol).
        True indicates that a value was assigned from an active
        NPSAT grid ID.

    stats : pandas.DataFrame, optional
        Returned only when return_stats=True.

        Contains the following fields:

        partition_id : Zero-based partition identifier.
        row_start    : First raster row of the partition.
        row_end      : Exclusive last raster row.
        col_start    : First raster column of the partition.
        col_end      : Exclusive last raster column.
        n_active     : Number of active raster cells.
        n_negative   : Number of negative values.
        n_zero       : Number of zero values.
        n_positive   : Number of positive values.
        min_value    : Minimum assigned value.
        max_value    : Maximum assigned value.
        mean_value   : Mean assigned value.
        sum_values   : Sum of assigned values.
        integral     : Sum of assigned values multiplied by
                       the raster cell area.

    Notes
    -----
    NPSAT gridded interpolant files store grid IDs starting
    from the southernmost row. The grid IDs are therefore
    reversed along the row axis to restore the conventional
    raster ordering.

    Negative grid IDs represent inactive cells. Negative data
    values associated with valid grid IDs are preserved.

    Partition locations are determined from the coordinates
    stored in the master file because these are written with
    greater numerical precision than the individual grid-file
    headers.

    Partitions are read individually to reduce peak memory
    requirements.

    The reference raster and the NPSAT interpolant must use
    the same coordinate reference system and grid alignment.

    For recharge expressed in m/day and raster dimensions
    expressed in meters, the integral represents the total
    recharge volume in m³/day.
    """

    import rasterio

    master_file = Path(master_file)
    reference_raster = Path(reference_raster)

    # ---------------------------------------------------------
    # Validate input arguments
    # ---------------------------------------------------------
    if not isinstance(period, (int, np.integer)) or period < 0:
        raise ValueError(
            "period must be a nonnegative integer."
        )

    if alignment_tol < 0:
        raise ValueError(
            "alignment_tol must be nonnegative."
        )

    # ---------------------------------------------------------
    # Read reference raster geometry
    # ---------------------------------------------------------
    with rasterio.open(reference_raster) as src:

        nrow = src.height
        ncol = src.width

        transform = src.transform

        dx = transform.a
        dy = abs(transform.e)

        xmin = src.bounds.left
        ymax = src.bounds.top

        if (
            transform.a <= 0
            or transform.e >= 0
            or not np.isclose(transform.b, 0)
            or not np.isclose(transform.d, 0)
        ):
            raise ValueError(
                "The reference raster must be north-up "
                "without rotation or shear."
            )

    cell_area = dx * dy

    # ---------------------------------------------------------
    # Read partition metadata
    # ---------------------------------------------------------
    partitions = read_partitioned_gridded_interpolant(
        str(master_file),
        read_values=False,
        read_grid=False
    )

    if len(partitions) == 0:
        raise ValueError(
            f"No partitions found in {master_file}"
        )

    # ---------------------------------------------------------
    # Initialize output arrays
    # ---------------------------------------------------------
    raster = np.full(
        (nrow, ncol),
        fill_value,
        dtype=np.float64
    )

    active_mask = np.zeros(
        (nrow, ncol),
        dtype=bool
    )

    records = []

    if show_progress:

        print(f"Master file: {master_file}")
        print(f"Raster dimensions: {nrow:,} × {ncol:,}")
        print(f"Cell dimensions: {dx} × {dy}")
        print(f"Number of partitions: {len(partitions)}")
        print(f"Selected period: {period}")
        print("-" * 70)

    # ---------------------------------------------------------
    # Process individual partitions
    # ---------------------------------------------------------
    for ip, part in enumerate(partitions):

        if part["Type"].upper() != "GRIDDED":
            raise ValueError(
                f"Partition {ip}: unsupported interpolant "
                f"type '{part['Type']}'."
            )

        # -----------------------------------------------------
        # Resolve grid and value file paths
        # -----------------------------------------------------
        grid_file = Path(part["grid_file"])
        value_file = Path(part["value_file"])

        if not grid_file.is_absolute():
            grid_file = master_file.parent / grid_file

        if not value_file.is_absolute():
            value_file = master_file.parent / value_file

        # -----------------------------------------------------
        # Read partition grid
        # -----------------------------------------------------
        grid = read_gridded_interpolant_grid(
            str(grid_file)
        )

        if grid["nlay"] != 1:
            raise ValueError(
                f"Partition {ip}: only single-layer "
                "gridded interpolants are supported."
            )

        # -----------------------------------------------------
        # Read the selected period only
        # -----------------------------------------------------
        try:

            values = np.loadtxt(
                value_file,
                dtype=np.float64,
                usecols=(period,),
                ndmin=1
            )

        except ValueError as exc:

            raise ValueError(
                f"Partition {ip}: unable to read period "
                f"{period} from {value_file}."
            ) from exc

        if not np.isfinite(values).all():
            raise ValueError(
                f"Partition {ip}: nonfinite data values."
            )

        # -----------------------------------------------------
        # Verify cell resolution
        # -----------------------------------------------------
        pdx, pdy = grid["cellsize"]

        if not np.allclose(
            [pdx, pdy],
            [dx, dy],
            rtol=0,
            atol=1e-6
        ):
            raise ValueError(
                f"Partition {ip}: cell size mismatch. "
                f"Expected ({dx}, {dy}), "
                f"received ({pdx}, {pdy})."
            )

        # -----------------------------------------------------
        # Convert NPSAT grid ordering to raster ordering
        # -----------------------------------------------------
        ids = np.asarray(
            grid["grid_ids"],
            dtype=np.int64
        )[::-1, :]

        nr, nc = ids.shape

        valid = ids >= 0

        n_active = int(np.count_nonzero(valid))

        if n_active > 0:

            max_id = ids[valid].max()

            if max_id >= len(values):
                raise ValueError(
                    f"Partition {ip}: maximum grid ID "
                    f"{max_id} exceeds the available "
                    f"{len(values)} value rows."
                )

        # -----------------------------------------------------
        # Determine partition extent from master coordinates
        # -----------------------------------------------------
        coords = np.asarray(
            part["coords"],
            dtype=np.float64
        )

        if (
            coords.ndim != 2
            or coords.shape[0] < 2
            or coords.shape[1] != 2
            or not np.isfinite(coords).all()
        ):
            raise ValueError(
                f"Partition {ip}: invalid master coordinates."
            )

        pxmin = coords[:, 0].min()
        pxmax = coords[:, 0].max()

        pymin = coords[:, 1].min()
        pymax = coords[:, 1].max()

        # -----------------------------------------------------
        # Verify partition dimensions
        # -----------------------------------------------------
        extent_ncol = (pxmax - pxmin) / dx
        extent_nrow = (pymax - pymin) / dy

        if (
            abs(extent_ncol - nc) > alignment_tol
            or abs(extent_nrow - nr) > alignment_tol
        ):
            raise ValueError(
                f"Partition {ip}: master extent does not "
                "match the grid dimensions."
            )

        # -----------------------------------------------------
        # Calculate row and column offsets
        # -----------------------------------------------------
        col_float = (pxmin - xmin) / dx
        row_float = (ymax - pymax) / dy

        c0 = int(round(col_float))
        r0 = int(round(row_float))

        if (
            abs(col_float - c0) > alignment_tol
            or abs(row_float - r0) > alignment_tol
        ):
            raise ValueError(
                f"Partition {ip}: spatial misalignment "
                "with the reference raster."
            )

        r1 = r0 + nr
        c1 = c0 + nc

        # -----------------------------------------------------
        # Verify partition bounds
        # -----------------------------------------------------
        if (
            r0 < 0
            or c0 < 0
            or r1 > nrow
            or c1 > ncol
        ):
            raise ValueError(
                f"Partition {ip}: partition extends beyond "
                "the reference raster dimensions."
            )

        # -----------------------------------------------------
        # Extract views of the output arrays
        # -----------------------------------------------------
        raster_block = raster[r0:r1, c0:c1]

        mask_block = active_mask[r0:r1, c0:c1]

        # -----------------------------------------------------
        # Check for overlapping active cells
        # -----------------------------------------------------
        n_overlap = np.count_nonzero(mask_block[valid])

        if n_overlap > 0:
            raise ValueError(
                f"Partition {ip}: {n_overlap:,} active "
                "cells overlap previously assigned cells."
            )

        # -----------------------------------------------------
        # Assign values using the local grid IDs
        # -----------------------------------------------------
        cell_values = values[ids[valid]]

        raster_block[valid] = cell_values
        mask_block[valid] = True

        # -----------------------------------------------------
        # Optional partition statistics
        # -----------------------------------------------------
        if return_stats:

            records.append({
                "partition_id": ip,
                "row_start": r0,
                "row_end": r1,
                "col_start": c0,
                "col_end": c1,
                "n_active": n_active,
                "n_negative": int(np.count_nonzero(
                    cell_values < 0
                )),
                "n_zero": int(np.count_nonzero(
                    cell_values == 0
                )),
                "n_positive": int(np.count_nonzero(
                    cell_values > 0
                )),
                "min_value": (
                    cell_values.min() if n_active else np.nan
                ),
                "max_value": (
                    cell_values.max() if n_active else np.nan
                ),
                "mean_value": (
                    cell_values.mean() if n_active else np.nan
                ),
                "sum_values": cell_values.sum(),
                "integral": cell_values.sum() * cell_area,
            })

        if show_progress:

            print(
                f"Partition {ip + 1:3d}/{len(partitions):3d}"
                f" | Active cells: {n_active:10,}"
                f" | Integral: "
                f"{cell_values.sum() * cell_area:16,.4f}"
            )

    # ---------------------------------------------------------
    # Final summary
    # ---------------------------------------------------------
    if show_progress:

        print("-" * 70)

        print(
            f"Total active cells: "
            f"{np.count_nonzero(active_mask):,}"
        )

        print(
            f"Total integral: "
            f"{np.sum(raster, where=active_mask) * cell_area:,.6f}"
        )

    # ---------------------------------------------------------
    # Return results
    # ---------------------------------------------------------
    if return_stats:

        stats = pd.DataFrame(records)

        return raster, active_mask, stats

    return raster, active_mask

