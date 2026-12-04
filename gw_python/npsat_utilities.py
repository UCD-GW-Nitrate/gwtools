import pandas as pd
import numpy as np
import geopandas as gpd
from shapely.geometry import Polygon, LineString
import plotly.graph_objects as go
from io import BytesIO

def read_urf_calc(prefix_filename, nproc, n_strml, por,
                  show_progress=False):

    col_names = [
        'SrcID', 'SrcInd', 'Eid', 'Sid', 'ER',
        'p_cdsX', 'p_cdsY', 'p_cdsZ', 'v_cds',
        'p_lndX', 'p_lndY', 'Len'
    ]

    data_cols = col_names[2:]

    msa_cols = [
        f"{suffix}{k}"
        for k in por
        for suffix in ['mean', 'std', 'Age']
    ]

    required_cols = data_cols + msa_cols

    urf_data = pd.DataFrame(
        np.nan, index=range(n_strml), columns=col_names
    )

    urf_msa = np.full((n_strml, 3 * len(por)), np.nan)

    errors = []

    error_cols = [
        'File', 'Rank', 'Line',
        'ExpectedCols', 'ActualCols',
        'NullBytes', 'Reason'
    ]

    ida = 0

    for ii in range(nproc):

        fname = prefix_filename + f"{ii}.dat"

        if show_progress:
            print(f"Reading {fname}")

        valid_lines = []
        valid_line_numbers = []
        n_errors_before = len(errors)

        # Read in binary mode to detect null bytes reliably
        with open(fname, 'rb') as f:

            header = f.readline()

            if not header.strip() or b'\x00' in header:
                raise ValueError(f"Invalid header in {fname}")

            header_cols = [
                col.strip()
                for col in header.decode('utf-8-sig').split(',')
            ]

            expected_cols = len(header_cols)

            missing_cols = [
                col for col in required_cols
                if col not in header_cols
            ]

            if missing_cols:
                raise KeyError(
                    f"Missing columns in {fname}: {missing_cols}"
                )

            for line_no, line in enumerate(f, start=2):

                stripped = line.strip()

                actual_cols = (
                    len(stripped.split(b','))
                    if stripped else 0
                )

                n_null = line.count(b'\x00')

                reasons = []

                if not stripped:
                    reasons.append("Empty line")

                if actual_cols != expected_cols:
                    reasons.append("Incorrect column count")

                if n_null > 0:
                    reasons.append("Contains null bytes")

                if reasons:

                    errors.append({
                        'File': fname,
                        'Rank': ii,
                        'Line': line_no,
                        'ExpectedCols': expected_cols,
                        'ActualCols': actual_cols,
                        'NullBytes': n_null,
                        'Reason': "; ".join(reasons)
                    })

                    continue

                valid_lines.append(line)
                valid_line_numbers.append(line_no)

        # Parse only structurally valid records
        if valid_lines:

            buffer = BytesIO(
                header + b''.join(valid_lines)
            )

            df = pd.read_csv(buffer, index_col=False)
            df.columns = df.columns.str.strip()

            # Check all fields for invalid numeric values
            numeric_df = df.apply(
                pd.to_numeric, errors='coerce'
            )

            invalid_mask = numeric_df.isna().any(axis=1)

            for jj in np.flatnonzero(invalid_mask.to_numpy()):

                invalid_cols = numeric_df.columns[
                    numeric_df.iloc[jj].isna()
                ].tolist()

                errors.append({
                    'File': fname,
                    'Rank': ii,
                    'Line': valid_line_numbers[jj],
                    'ExpectedCols': expected_cols,
                    'ActualCols': expected_cols,
                    'NullBytes': 0,
                    'Reason': (
                        "Invalid or missing numeric values: "
                        + ", ".join(invalid_cols)
                    )
                })

            df = numeric_df.loc[~invalid_mask]

            nrows = len(df)
            idb = ida + nrows

            if idb > n_strml:
                raise ValueError(
                    f"Number of valid streamlines exceeds "
                    f"preallocated size ({n_strml}) in {fname}"
                )

            # Populate streamline information
            urf_data.iloc[
                ida:idb, urf_data.columns.get_loc('SrcID')
            ] = ii

            urf_data.iloc[
                ida:idb, urf_data.columns.get_loc('SrcInd')
            ] = np.arange(ida, idb)

            urf_data.iloc[ida:idb, 2:] = (
                df[data_cols].to_numpy()
            )

            # Populate mean, std and Age for each porosity
            urf_msa[ida:idb, :] = df[msa_cols].to_numpy()

            ida = idb

        else:
            nrows = 0

        if show_progress:

            n_skipped = len(errors) - n_errors_before

            print(
                f"  Valid: {nrows:,} | "
                f"Skipped: {n_skipped:,}"
            )

    # Remove unused preallocated rows
    urf_data = urf_data.iloc[:ida].reset_index(drop=True)
    urf_msa = urf_msa[:ida].copy()

    urf_errors = pd.DataFrame(errors, columns=error_cols)

    if not urf_errors.empty:
        urf_errors = urf_errors.sort_values(
            ['Rank', 'Line']
        ).reset_index(drop=True)

    if show_progress:
        print(f"\nTotal valid streamlines: {ida:,}")
        print(f"Total skipped records: {len(urf_errors):,}")

    return urf_data, urf_msa, urf_errors

def calculate_well_travel_time(wells, urf_data, urfs_msa, age_col=2):
    results = []

    # Pre-extract travel times for speed
    ages = urfs_msa[:, age_col]

    for eid in wells['Eid']:
        mask = urf_data['Eid'] == eid
        if not mask.any():
            # If no URF records exist for this well
            results.append({'Eid': eid, 'Age': np.nan})
            continue

        # Extract weights and ages
        weights = urf_data.loc[mask, 'v_cds'].values
        ages_subset = ages[mask.values]

        # Compute weighted average (weights are not normalized)
        total_weight = weights.sum()
        if total_weight == 0:
            avg_age = np.nan
        else:
            avg_age = np.dot(weights, ages_subset) / total_weight

        results.append({'Eid': eid, 'Age': avg_age})

    return pd.DataFrame(results)

def write_scattered(filename, data, tri, hor_interp, ver_interp = None, dim = '3D'):
    n_points, n_cols = data.shape
    n_tri = tri.shape[0]
    n_props = n_cols - 2

    with open(filename, 'w') as f:
        f.write("SCATTERED\n")
        f.write(f"{dim}\n")
        if dim == '3D':
            f.write(f"{hor_interp} {ver_interp}\n")
        else:
            f.write(f"{hor_interp}\n")

        f.write(f"{n_points} {n_props} {n_tri}\n")

        # Write data block
        np.savetxt(f, data, fmt="%.3f")

        # Write triangulation block (convert to 1-based indices for output)
        np.savetxt(f, tri, fmt="%d")

def mesh_to_gdf(mesh, crs):
    nodes = mesh['nodes'][:,:2]
    elements = mesh['elements']

    polygons = []
    for elem in elements:
        try:
            coords = [tuple(nodes[i]) for i in elem]
            poly = Polygon(coords)
            if poly.is_valid:
                polygons.append(poly)
            else:
                polygons.append(poly.buffer(0))
        except Exception as e:
            print(f"Error processing element {elem}: {e}")


    gdf = gpd.GeoDataFrame({'elem_id': range(len(polygons))},
                           geometry=polygons, crs=crs)

    return gdf

def read_streams(filename, crs=3310):
    """
    Reads a custom file with N features, each having nv points and attributes R and W,
    and returns a GeoDataFrame with LineString geometries and R, W fields.
    """
    geometries = []
    R_list = []
    W_list = []
    streams = []

    with open(filename, "r") as f:
        # First line: number of features
        N = int(f.readline().strip())

        for _ in range(N):
            # Read feature header: nv, R, W
            header = f.readline().strip().split()
            nv = int(header[0])
            R = float(header[1])
            if nv == 2:
                W = float(header[2])
            else:
                W = np.nan

            # Read nv lines of coordinates
            coords = np.array(
                [list(map(float, f.readline().strip().split()))
                 for _ in range(nv)],
                dtype=float,
            )

            # Store original coordinates
            streams.append(coords)

            # coords = []
            # for _ in range(nv):
            #     x, y = map(float, f.readline().strip().split())
            #     coords.append((x, y))
            if nv == 2:
                # two points -> rectangular polygon
                (x1, y1), (x2, y2) = coords
                # direction vector
                dx, dy = x2 - x1, y2 - y1
                length = np.hypot(dx, dy)
                # normalized perpendicular vector
                nx, ny = -dy / length, dx / length
                # offsets (W on each side)
                p1_left = (x1 + W * nx, y1 + W * ny)
                p1_right = (x1 - W * nx, y1 - W * ny)
                p2_left = (x2 + W * nx, y2 + W * ny)
                p2_right = (x2 - W * nx, y2 - W * ny)
                # order the corners to make a proper polygon
                geom = Polygon([p1_left, p2_left, p2_right, p1_right])
            else:
                # more than two points -> polygon from coordinates
                geom = Polygon(coords)

            geometries.append(geom)
            R_list.append(R)
            W_list.append(W)

    # Create GeoDataFrame
    gdf = gpd.GeoDataFrame({"R": R_list, "W": W_list}, geometry=geometries)
    gdf.set_crs(crs, inplace=True)

    return gdf, streams

def read_mesh(filename):
    with open(filename, 'r') as f:
        # --- Read Nnodes and Nelem ---
        first_line = f.readline().strip().split()
        if len(first_line) < 2:
            raise ValueError("First line must contain Nnodes and Nelem.")
        Nnodes, Nelem = map(int, first_line[:2])

        # --- Read node coordinates ---
        nodes = np.loadtxt(f, max_rows=Nnodes)

        if nodes.shape[1] != 3:
            raise ValueError("Node block must have exactly 3 columns (X, Y, Z).")

        # --- Read element connectivity ---
        elements = np.loadtxt(f, max_rows=Nelem, dtype=int)

        if elements.shape[1] != 4:
            raise ValueError("Element block must have exactly 4 node IDs per element.")

    return {'nodes': nodes,
            'elements':elements}

def polygon_to_avg_line(gdf):
    """
    From a polygon GeoDataFrame, create a new line GeoDataFrame where:
    - First point = average of vertices 0 and 3
    - Second point = average of vertices 1 and 2
    """

    new_geoms = []

    for idx, row in gdf.iterrows():
        poly = row.geometry
        exterior = list(poly.exterior.coords)

        if len(exterior) < 4:
            raise ValueError(f"Polygon at index {idx} has fewer than 4 vertices.")

        # Extract first 4 vertices
        p0 = exterior[0]
        p1 = exterior[1]
        p2 = exterior[2]
        p3 = exterior[3]

        # Compute averages
        avg03 = ((p0[0] + p3[0]) / 2, (p0[1] + p3[1]) / 2)
        avg12 = ((p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2)

        # Create line
        line = LineString([avg03, avg12])
        new_geoms.append(line)

    # Build new GeoDataFrame
    return gpd.GeoDataFrame(geometry=new_geoms, crs=gdf.crs)


def read_scattered(filename):
    """
    Read an ASCII "SCATTERED" data file.

    Expected format
    ----------------
    Line 1 : "SCATTERED"                      (literal keyword, mandatory)
    Line 2 : "3D" or "2D"                     (dimensionality flag)
    Line 3 : interpolation method(s)
               - 3D -> "<xy_interp> <z_interp>"   e.g. "LINEAR NEAREST"
               - 2D -> "<xy_interp>"              e.g. "LINEAR"
    Line 4 : Nnodes  Ndata  Ntriangles
    Next Nnodes lines (node/data block):
               - X  Y  V1 ELEV1  V2 ELEV2 ... Vk ELEVk [V(k+1)]
                 Ndata (from line 4) is the TOTAL number of columns after
                 X,Y -- not a pair count. Those Ndata columns are read as
                 (V, ELEV) pairs:
                   - Ndata even -> Ndata/2 complete pairs, no trailing V
                   - Ndata odd  -> (Ndata-1)/2 pairs, plus one trailing
                                   unpaired V(k+1) with no elevation
                 2D files are the special case Ndata=1: 0 pairs + 1 V,
                 i.e. plain "X Y V".
    Next Ntriangles lines : i  j  k            (1-based or 0-based node
                                                 indices forming a triangle)

    Returns
    -------
    dict with keys:
        'XY'        : (Nnodes, 2)   ndarray of X,Y coordinates
        'V'         : (Nnodes, n_value_cols) ndarray of data values, where
                      n_value_cols = Ndata//2 (+1 if Ndata is odd)
        'ELEV'      : (Nnodes, Ndata//2) ndarray of elevations
                      (empty ndarray for 2D files)
        'XYinterp'  : str, the horizontal interpolation method
        'Zinterp'   : str or None, the vertical interpolation method
                      (None for 2D files)
        'triangles' : (Ntriangles, 3) ndarray of int, triangle connectivity
    """
    with open(filename, 'r') as f:
        # keep only non-blank lines, strip trailing/leading whitespace
        raw_lines = [ln.strip() for ln in f if ln.strip() != '']

    if len(raw_lines) < 4:
        raise ValueError("File is too short to be a valid SCATTERED file.")

    # --- header -----------------------------------------------------
    keyword = raw_lines[0].split()[0].upper()
    if keyword != 'SCATTERED':
        raise ValueError(
            f"Expected first line to be 'SCATTERED', got '{raw_lines[0]}'"
        )

    dim = raw_lines[1].split()[0].upper()
    if dim not in ('2D', '3D'):
        raise ValueError(f"Expected '2D' or '3D' on line 2, got '{raw_lines[1]}'")

    interp_tokens = raw_lines[2].split()
    if dim == '3D':
        if len(interp_tokens) < 2:
            raise ValueError(
                "3D files require two interpolation methods "
                "(xy_interp z_interp) on line 3."
            )
        xy_interp, z_interp = interp_tokens[0], interp_tokens[1]
    else:
        if len(interp_tokens) < 1:
            raise ValueError("2D files require one interpolation method on line 3.")
        xy_interp, z_interp = interp_tokens[0], None

    counts = raw_lines[3].split()
    if len(counts) < 3:
        raise ValueError(
            "Line 4 must contain Nnodes, Ndata and Ntriangles."
        )
    Nnodes, Ndata, Ntriangles = (int(v) for v in counts[:3])

    # --- node / data block -------------------------------------------
    data_start = 4
    data_end = data_start + Nnodes
    node_lines = raw_lines[data_start:data_end]

    if len(node_lines) != Nnodes:
        raise ValueError(
            f"Expected {Nnodes} node data lines, found {len(node_lines)}."
        )

    XY = np.empty((Nnodes, 2), dtype=float)

    # Ndata is the TOTAL number of columns after X,Y (not a pair count).
    # Those columns follow the pattern V1 ELEV1 V2 ELEV2 ... Vk ELEVk [V(k+1)]:
    #   - Ndata even -> Ndata/2 complete (V, ELEV) pairs, no trailing V
    #   - Ndata odd  -> (Ndata-1)/2 complete pairs, plus one trailing
    #                   unpaired V(k+1) with no matching elevation
    # (2D files naturally fall out of this with Ndata=1: 0 pairs + 1 V.)
    n_pairs = Ndata // 2
    has_extra = (Ndata % 2) == 1
    n_value_cols = n_pairs + (1 if has_extra else 0)

    V = np.empty((Nnodes, n_value_cols), dtype=float)
    ELEV = np.empty((Nnodes, n_pairs), dtype=float) if dim == '3D' else np.empty((0, 0))

    for i, line in enumerate(node_lines):
        vals = [float(x) for x in line.split()]

        if len(vals) < 2:
            raise ValueError(f"Node line {i + 1} does not contain X, Y values.")

        XY[i, 0], XY[i, 1] = vals[0], vals[1]
        rest = vals[2:]

        if len(rest) != Ndata:
            raise ValueError(
                f"Node line {i + 1} expected {Ndata} entries after X,Y "
                f"(per header Ndata), found {len(rest)}."
            )

        pairs = rest[:2 * n_pairs]
        V[i, :n_pairs] = pairs[0::2]
        if dim == '3D':
            ELEV[i, :] = pairs[1::2]
        if has_extra:
            V[i, n_pairs] = rest[2 * n_pairs]  # trailing V(k+1), no elevation

    # --- triangle block -------------------------------------------------
    tri_start = data_end
    tri_end = tri_start + Ntriangles
    tri_lines = raw_lines[tri_start:tri_end]

    if len(tri_lines) != Ntriangles:
        raise ValueError(
            f"Expected {Ntriangles} triangle lines, found {len(tri_lines)}."
        )

    triangles = np.empty((Ntriangles, 3), dtype=int)
    for i, line in enumerate(tri_lines):
        vals = [int(float(x)) for x in line.split()[:3]]
        if len(vals) != 3:
            raise ValueError(f"Triangle line {i + 1} does not contain 3 indices.")
        triangles[i, :] = vals

    return {
        'XY': XY,
        'V': V,
        'ELEV': ELEV,
        'XYinterp': xy_interp,
        'Zinterp': z_interp,
        'triangles': triangles,
    }


import pandas as pd


def read_wells(filename):
    """
    Read an ASCII wells file.

    Expected format
    ----------------
    Line 1 : Nwells               (number of wells to follow; not strictly
                                    needed since the rest of the file is
                                    read directly, but validated if present)
    Remaining lines : X  Y  Top  Bottom  Q      (one well per line)

    Parameters
    ----------
    filename : str
        Path to the wells file.

    Returns
    -------
    pandas.DataFrame
        Columns: X, Y, Top, Bottom, Q
    """
    with open(filename, 'r') as f:
        lines = [ln.strip() for ln in f if ln.strip() != '']

    if len(lines) < 1:
        raise ValueError("File is empty.")

    Nwells = int(float(lines[0]))
    well_lines = lines[1:]

    if len(well_lines) != Nwells:
        raise ValueError(
            f"Header declares {Nwells} wells but found {len(well_lines)} "
            f"data lines."
        )

    rows = []
    for i, line in enumerate(well_lines):
        vals = [float(x) for x in line.split()]
        if len(vals) != 5:
            raise ValueError(
                f"Well line {i + 1} expected 5 columns (X, Y, Top, Bottom, "
                f"Q), found {len(vals)}."
            )
        rows.append(vals)

    df = pd.DataFrame(rows, columns=['X', 'Y', 'Top', 'Bottom', 'Q'])
    return df

def read_bc(filename):
    """
    Read boundary conditions from a NPSAT boundary file.

    Returns
    -------
    list of dict
        Each dictionary contains:
        {
            "type": str,
            "nv": int,
            "val": float or str,
            "vertices": np.ndarray of shape (nv, 2)
        }
    """

    boundaries = []

    with open(filename, "r") as f:
        # Number of boundary conditions
        N = int(f.readline().strip())

        for _ in range(N):

            # Boundary header: TYPE nv val
            line = f.readline().strip().split()

            bc_type = line[0]
            nv = int(line[1])

            # val may be either numeric or a string
            try:
                val = float(line[2])
            except ValueError:
                val = line[2]

            # Vertices
            vertices = np.empty((nv, 2), dtype=float)

            for i in range(nv):
                vertices[i, :] = [
                    float(v) for v in f.readline().split()
                ]

            boundaries.append({
                "type": bc_type,
                "nv": nv,
                "val": val,
                "vertices": vertices
            })

    return boundaries


def read_multi_rect(filename):
    """
    Read a MULTIRECT boundary/area file with the format:

        MULTIRECT
        N
        interp_type interp_file
        xmin ymin xmax ymax
        interp_type interp_file
        xmin ymin xmax ymax
        ...  (repeated N times)

    Returns
    -------
    list of dict, each with keys:
        'type' : str            - interpolation type (e.g. "GRIDDED")
        'file' : str            - interpolation data filename
        'bbox' : np.ndarray     - 2x2 array [[xmin, ymin], [xmax, ymax]]
    """
    with open(filename, 'r') as f:
        lines = [line.strip() for line in f if line.strip()]

    idx = 0
    keyword = lines[idx]; idx += 1
    if keyword != 'MULTIRECT':
        raise ValueError(f"Expected 'MULTIRECT' keyword, got '{keyword}'")

    n = int(lines[idx]); idx += 1

    area_list = []
    for _ in range(n):
        interp_type, interp_file = lines[idx].split(); idx += 1
        xmin, ymin, xmax, ymax = map(float, lines[idx].split()); idx += 1

        area_list.append({
            'type': interp_type,
            'file': interp_file,
            'bbox': np.array([[xmin, ymin], [xmax, ymax]])
        })

    return area_list


def plot_triangulation(xy, v, triangles, as_surface=False, show_edges=False,
                        colorscale='Viridis', title='Triangulated field'):
    """
    Plot a triangulated 2D field using plotly graph_objects.

    Parameters
    ----------
    xy : (n_nodes, 2) array
        Node coordinates.
    v : (n_nodes,) array
        Scalar values at nodes (one column of V).
    triangles : (n_tria, 3) array
        Node indices (0-based) forming each triangle.
    as_surface : bool
        If True, plot as a 3D surface with z = v (elevation).
        If False, plot as a flat 2D triangulated color map (z = 0, top-down view).
    show_edges : bool
        If True, overlay triangle edges as black lines.
    colorscale : str
        Plotly colorscale name.
    title : str
        Plot title.

    Returns
    -------
    fig : plotly.graph_objects.Figure
    """
    x, y = xy[:, 0], xy[:, 1]
    z = v if as_surface else np.zeros_like(v)
    i, j, k = triangles[:, 0], triangles[:, 1], triangles[:, 2]

    fig = go.Figure()

    fig.add_trace(go.Mesh3d(
        x=x, y=y, z=z,
        i=i, j=j, k=k,
        intensity=v,
        colorscale=colorscale,
        colorbar=dict(title='V'),
        flatshading=True,
        name='field'
    ))

    if show_edges:
        # build edge coordinates (with None separators) for triangle wireframe
        edge_x, edge_y, edge_z = [], [], []
        for tri in triangles:
            for a, b in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])]:
                edge_x += [x[a], x[b], None]
                edge_y += [y[a], y[b], None]
                edge_z += [z[a], z[b], None]

        fig.add_trace(go.Scatter3d(
            x=edge_x, y=edge_y, z=edge_z,
            mode='lines',
            line=dict(color='black', width=1),
            name='mesh edges',
            hoverinfo='skip'
        ))

    if as_surface:
        scene = dict(
            xaxis_title='x', yaxis_title='y', zaxis_title='V',
            aspectmode='data'
        )
    else:
        # flat top-down view: force camera straight down, no z extent visible
        scene = dict(
            xaxis_title='x', yaxis_title='y', zaxis=dict(visible=False),
            aspectmode='data',
            camera=dict(eye=dict(x=0, y=0, z=2.5), up=dict(x=0, y=1, z=0))
        )

    fig.update_layout(title=title, scene=scene)

    return fig
