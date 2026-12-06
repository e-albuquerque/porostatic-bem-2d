from pathlib import Path
import input_data
import meshio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def comp_node_and_normal(elem, nodes):
    """
    Calcula o ponto médio (nó de colocação do elemento constante) e o vetor normal
    unitário externo para cada elemento de contorno, seguindo a convenção do POROSTATIC:
    normal = ((y2 - y1)/L, -(x2 - x1)/L).
    """
    num_elements = elem.shape[0]
    node_med = np.zeros((num_elements, 2), dtype=float)
    normal = np.zeros((num_elements, 2), dtype=float)

    for i in range(num_elements):
        node1, node2 = elem[i]
        x1, y1 = nodes[node1, :2]
        x2, y2 = nodes[node2, :2]

        node_med[i] = [(x1 + x2) / 2.0, (y1 + y2) / 2.0]
        length = np.hypot(x2 - x1, y2 - y1)
        normal[i] = [(y2 - y1) / length, (x1 - x2) / length]

    return node_med, normal


def _extract_real_bc(val):
    """Converte valor prescrito escalar real (ou lista legada [val, ...]) em float."""
    if isinstance(val, (list, tuple, np.ndarray)):
        return float(np.real(val[0]))
    if isinstance(val, complex):
        return float(val.real)
    return float(val)


def mount_bcs(segments, bc_info):
    """
    Monta as matrizes de códigos (KODE) e valores reais (BC) das condições
    de contorno poroelásticas estacionárias para cada elemento constante:
      - coluna 0: mecânica na direção x1 (0 = deslocamento u1, 1 = tração total t1)
      - coluna 1: mecânica na direção x2 (0 = deslocamento u2, 1 = tração total t2)
      - coluna 2: hidráulica de Darcy    (0 = poropressão p,   1 = fluxo normal qn)
    """
    num_elements = len(segments)
    type_bcs = np.zeros((num_elements, 3), dtype=np.int64)
    val_bcs = np.zeros((num_elements, 3), dtype=np.float64)

    seg_to_bc = {bc_data['segment']: bc_data for bc_data in bc_info.values()}

    for i, segment_index in enumerate(segments):
        if segment_index not in seg_to_bc:
            raise KeyError(
                f"Tag física {segment_index} do elemento {i} não possui condição de contorno em input_data()."
            )
        bc_data = seg_to_bc[segment_index]
        vx = _extract_real_bc(bc_data['value_x'])
        vy = _extract_real_bc(bc_data['value_y'])
        vp = _extract_real_bc(bc_data['value_p'])

        type_bcs[i, :] = [bc_data['type_x'], bc_data['type_y'], bc_data['type_p']]
        val_bcs[i, :] = [vx, vy, vp]

    return type_bcs, val_bcs


def order_boundary_elements(line_elements, segments, coordinates, tri_elements=None):
    """
    Orienta e organiza os elementos retilíneos de contorno extraídos do Gmsh,
    suportando tanto domínios simplesmente conexos quanto multiplamente conexos
    (ex.: cilindro/poço vazado, placa porosa com furos, galerias ou cavidades):
      1. Usa os triângulos adjacentes do domínio 2D para garantir que a normal
         externa ((y2 - y1)/L, (x1 - x2)/L) aponte sempre para FORA do sólido
         (sentido anti-horário no contorno externo e sentido horário nos furos).
      2. Agrupa e encadeia cada contorno fechado/aberto sequencialmente.
    """
    elems = np.array(line_elements, dtype=int, copy=True)
    segs = np.array(segments, dtype=int, copy=True)
    num_elems = elems.shape[0]

    has_triangles = tri_elements is not None and len(tri_elements) > 0
    if has_triangles:
        for i in range(num_elems):
            n1, n2 = elems[i]
            mask = np.isin(tri_elements, n1).any(axis=1) & np.isin(tri_elements, n2).any(axis=1)
            adj_idx = np.where(mask)[0]
            if len(adj_idx) > 0:
                tri = tri_elements[adj_idx[0]]
                centroid = coordinates[tri, :2].mean(axis=0)
                mid = 0.5 * (coordinates[n1, :2] + coordinates[n2, :2])
                eta = np.array([
                    coordinates[n2, 1] - coordinates[n1, 1],
                    coordinates[n1, 0] - coordinates[n2, 0],
                ])
                if np.dot(eta, mid - centroid) < 0.0:
                    elems[i] = [n2, n1]

    start_lookup = {}
    for idx, n1 in enumerate(elems[:, 0]):
        start_lookup.setdefault(int(n1), []).append(idx)

    end_nodes = set(elems[:, 1].tolist())
    open_starts = [idx for idx, n1 in enumerate(elems[:, 0]) if int(n1) not in end_nodes]

    visited = np.zeros(num_elems, dtype=bool)
    order = []

    while len(order) < num_elems:
        unvisited_open = [idx for idx in open_starts if not visited[idx]]
        curr = unvisited_open[0] if unvisited_open else int(np.where(~visited)[0][0])

        comp = [curr]
        visited[curr] = True
        while True:
            next_node = int(elems[curr, 1])
            candidates = [idx for idx in start_lookup.get(next_node, []) if not visited[idx]]
            if not candidates:
                break
            curr = candidates[0]
            comp.append(curr)
            visited[curr] = True

        order.extend(comp)

    elems = elems[order]
    segs = segs[order]

    if not has_triangles and elems[-1, 1] == elems[0, 0]:
        x1, y1 = coordinates[elems[:, 0], 0], coordinates[elems[:, 0], 1]
        x2, y2 = coordinates[elems[:, 1], 0], coordinates[elems[:, 1], 1]
        if np.sum(x1 * y2 - x2 * y1) < 0.0:
            elems = elems[::-1, ::-1].copy()
            segs = segs[::-1].copy()

    return elems, segs


def compute_inodes(file_name, bound_cond):
    """
    Lê o arquivo de malha do Gmsh (<file_name>.msh), orienta os elementos de contorno
    constantes (incluindo furos/cavidades/poços) e associa as condições de contorno.
    """
    msh_file = file_name if file_name.endswith('.msh') else file_name + '.msh'
    mesh = meshio.read(msh_file)

    coordinates = mesh.points
    raw_line_elements = mesh.cells_dict['line']
    tri_elements = mesh.cells_dict.get('triangle', np.empty((0, 3), dtype=int))
    raw_segments = mesh.cell_data_dict['gmsh:physical']['line']
    edges = mesh.field_data

    line_elements, segments = order_boundary_elements(
        raw_line_elements, raw_segments, coordinates, tri_elements
    )

    bc_info = {}
    for key, value in bound_cond.items():
        if key not in edges:
            raise KeyError(
                f"Physical Curve '{key}' definida em input_data() não encontrada em '{msh_file}'. "
                f"Grupos disponíveis: {list(edges.keys())}"
            )
        segment = int(edges[key][0])
        type_p = value['type_p'] if 'type_p' in value else value['type_t']
        value_p = value['value_p'] if 'value_p' in value else value['value_t']
        bc_info[key] = {
            'type_x': int(value['type_x']),
            'value_x': value['value_x'],
            'type_y': int(value['type_y']),
            'value_y': value['value_y'],
            'type_p': int(type_p),
            'value_p': value_p,
            'segment': segment,
            'edge': edges[key],
        }

    boundary_nodes = np.unique(line_elements)
    all_nodes = np.unique(tri_elements) if len(tri_elements) > 0 else boundary_nodes
    internal_nodes = [node for node in all_nodes if node not in boundary_nodes]

    return {
        'boundary_nodes': boundary_nodes,
        'internal_nodes': internal_nodes,
        'all_nodes': all_nodes,
        'coordinates': coordinates,
        'elements': line_elements,
        'tri_elements': tri_elements,
        'segments': segments,
        'bc_info': bc_info,
    }


def show_problem(node_med, normal, coord, elements, type_bcs, val_bcs, tri, int_points=None, output_file='malha_cc.png'):
    """
    Visualiza a malha do Gmsh, os elementos constantes de contorno, vetores normais
    externos, condições de contorno mecânicas/hidráulicas e pontos internos de avaliação.
    """
    b_nodes = np.unique(elements)
    x_min, x_max = np.min(coord[b_nodes, 0]), np.max(coord[b_nodes, 0])
    y_min, y_max = np.min(coord[b_nodes, 1]), np.max(coord[b_nodes, 1])
    delta_x, delta_y = max(x_max - x_min, 1e-6), max(y_max - y_min, 1e-6)
    char_len = max(delta_x, delta_y)

    fig, ax = plt.subplots(figsize=(7.6, 7.8))
    ax.grid(True, linestyle='--', alpha=0.4)

    # Malha de referência do domínio 2D
    if tri is not None and len(tri) > 0:
        ax.triplot(coord[:, 0], coord[:, 1], tri, color='lightgray', linewidth=0.55, zorder=1)

    # Segmentos dos elementos constantes de contorno
    for idx_e, (n1, n2) in enumerate(elements):
        lbl = 'Elemento constante' if idx_e == 0 else None
        ax.plot(
            [coord[n1, 0], coord[n2, 0]],
            [coord[n1, 1], coord[n2, 1]],
            color='darkslategray', linewidth=1.3, zorder=2, label=lbl
        )

    # Vetores normais unitários externos
    ax.quiver(
        node_med[:, 0], node_med[:, 1],
        normal[:, 0] * (0.065 * char_len), normal[:, 1] * (0.065 * char_len),
        color='dimgray', angles='xy', scale_units='xy', scale=1.0,
        width=0.0032, label='Normal externa $\\mathbf{n}$', zorder=3
    )

    # Condições mecânicas nos nós de contorno
    constrained = (type_bcs[:, 0] == 0) | (type_bcs[:, 1] == 0)
    all_traction = (type_bcs[:, 0] == 1) & (type_bcs[:, 1] == 1)

    if np.any(constrained):
        ax.plot(
            node_med[constrained, 0], node_med[constrained, 1],
            'ro', markersize=4.8, label=r'Deslocamento prescrito ($u_1$ ou $u_2$)', zorder=4
        )
    if np.any(all_traction):
        ax.plot(
            node_med[all_traction, 0], node_med[all_traction, 1],
            'bs', markersize=4.4, label=r'Tração total prescrita ($t_1, t_2$)', zorder=4
        )

    # Condições hidráulicas (poropressão pressurizada p > 0, drenada p <= 0 ou fluxo de Darcy q_n)
    press_presc = type_bcs[:, 2] == 0
    flux_presc = type_bcs[:, 2] == 1
    if np.any(press_presc):
        high_p_mask = press_presc & (val_bcs[:, 2] > 0.0)
        drained_mask = press_presc & (val_bcs[:, 2] <= 0.0)
        if np.any(high_p_mask):
            ax.plot(
                node_med[high_p_mask, 0], node_med[high_p_mask, 1],
                'o', markerfacecolor='none', markeredgecolor='crimson',
                markeredgewidth=1.8, markersize=9.5,
                label=r'Poropressão prescrita ($p > 0$)', zorder=5
            )
        if np.any(drained_mask):
            ax.plot(
                node_med[drained_mask, 0], node_med[drained_mask, 1],
                'o', markerfacecolor='none', markeredgecolor='darkcyan',
                markeredgewidth=1.6, markersize=8.8,
                label=r'Contorno drenado ($p \leq 0$)', zorder=5
            )
    if np.any(flux_presc):
        ax.plot(
            node_med[flux_presc, 0], node_med[flux_presc, 1],
            '^', markerfacecolor='none', markeredgecolor='darkorange',
            markeredgewidth=1.5, markersize=8.5,
            label=r'Fluxo de Darcy prescrito ($q_n$)', zorder=5
        )

    # Vetores de tração mecânica aplicada não nula
    tx = np.where(type_bcs[:, 0] == 1, val_bcs[:, 0], 0.0)
    ty = np.where(type_bcs[:, 1] == 1, val_bcs[:, 1], 0.0)
    t_mag = np.hypot(tx, ty)
    loaded = t_mag > 0.0
    if np.any(loaded):
        max_t = np.max(t_mag[loaded])
        arrow_scale = (0.12 * char_len) / max_t
        ax.quiver(
            node_med[loaded, 0] - tx[loaded] * arrow_scale,
            node_med[loaded, 1] - ty[loaded] * arrow_scale,
            tx[loaded] * arrow_scale,
            ty[loaded] * arrow_scale,
            color='royalblue', angles='xy', scale_units='xy', scale=1.0,
            width=0.005, label='Tração aplicada', zorder=6
        )

    # Pontos internos de avaliação
    if int_points is not None and len(int_points) > 0:
        ipts = np.asarray(int_points, dtype=float)
        ax.plot(
            ipts[:, 0], ipts[:, 1], 'g*', markersize=7.5,
            label=f'Pontos internos ({len(ipts)})', zorder=7
        )

    ax.set_aspect('equal')
    ax.set_xlim(x_min - 0.16 * delta_x, x_max + 0.16 * delta_x)
    ax.set_ylim(y_min - 0.16 * delta_y, y_max + 0.18 * delta_y)
    ax.set_xlabel('$x_1$ [m]')
    ax.set_ylabel('$x_2$ [m]')
    ax.set_title('Malha de Contorno, Normais Externas e Condições Poroelásticas 2D')

    handles, labels = ax.get_legend_handles_labels()
    ax.legend(
        handles, labels,
        loc='upper center',
        bbox_to_anchor=(0.5, -0.10),
        ncol=2,
        frameon=True,
        fontsize=8.8,
    )
    fig.subplots_adjust(bottom=0.23)
    fig.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"Figura da malha e condições de contorno salva em '{output_file}'!")


def _fmt_real(val, force_dot=False):
    """Formata número real em formato livre compatível com READ(INP,*) em Fortran."""
    v = 0.0 if abs(float(val)) < 1e-15 else float(val)
    s = f"{v:.12g}"
    if force_dot and "." not in s and "e" not in s.lower():
        s += "."
    return s


def create_poroelastic_input_file(
    filename,
    inp_data,
    computed_data_arg=None,
    type_bcs_arg=None,
    val_bcs_arg=None,
    int_points=None,
    title=None,
):
    """
    Gera o arquivo de entrada ('porostatic2d.dat') para o solver Fortran 2008
    (porostatic.f90) com matriz explícita de conectividade (suportando furos/poços):
      1. TITLE
      2. NP, NE, LN, IPLANE  (pontos extremos, elementos, pontos internos, 1=def.plana / 2=tensão plana)
      3. G, NU, KAPPA, ALPHA_BIOT (propriedades físicas reais drenadas e hidráulicas)
      4. X(I), Y(I) para I=1..NP
      5. N1(J), N2(J) para J=1..NE (conectividade 1-based)
      6. KODE_X, BC_X, KODE_Y, BC_Y para J=1..NE (valores reais: 0=u_i, 1=t_i)
      7. KODE_P, BC_P para J=1..NE (valores reais: 0=p, 1=q_n)
      8. CX(K), CY(K) para K=1..LN (se LN > 0)
    """
    data = (
        computed_data_arg
        if computed_data_arg is not None
        else compute_inodes(inp_data['file_name'], inp_data['bound_cond'])
    )

    coords = np.asarray(data['coordinates'], dtype=float)
    elements = np.asarray(data['elements'], dtype=int)
    segments = np.asarray(data['segments'], dtype=int)
    num_elements = elements.shape[0]

    if type_bcs_arg is None or val_bcs_arg is None:
        tbcs, vbcs = mount_bcs(segments, data['bc_info'])
    else:
        tbcs, vbcs = type_bcs_arg, val_bcs_arg

    unique_bnode_ids = []
    node_map = {}
    for n1, n2 in elements:
        for nid in (int(n1), int(n2)):
            if nid not in node_map:
                node_map[nid] = len(unique_bnode_ids) + 1
                unique_bnode_ids.append(nid)

    boundary_coords = coords[unique_bnode_ids, :2]
    num_points = boundary_coords.shape[0]
    connectivity = np.array(
        [[node_map[int(n1)], node_map[int(n2)]] for n1, n2 in elements], dtype=int
    )

    job_title = (title if title is not None else inp_data.get('title', 'POROSTATIC 2D BEM')).strip()[:80]
    iplane = int(inp_data.get('iplane', 1))

    raw_ipts = int_points if int_points is not None else inp_data.get('int_points', [])
    if raw_ipts is None or len(raw_ipts) == 0:
        ipts = np.empty((0, 2), dtype=float)
    else:
        ipts = np.atleast_2d(np.asarray(raw_ipts, dtype=float))[:, :2]
    num_internal_points = ipts.shape[0]

    poisson_ratio = float(inp_data['nu'])
    shear_modulus = (
        float(inp_data['G'])
        if 'G' in inp_data
        else float(inp_data['E']) / (2.0 * (1.0 + poisson_ratio))
    )
    kappa = float(inp_data['kappa'])
    alpha_biot = float(inp_data['alpha_biot'])

    with open(filename, 'w', encoding='utf-8', newline='\n') as f:
        # 1. Título
        f.write(f"{job_title}\n")

        # 2. NP, NE, LN, IPLANE
        f.write(f" {num_points} {num_elements} {num_internal_points} {iplane}\n")

        # 3. Propriedades físicas poroelásticas estacionárias (G, nu, kappa, alpha_biot)
        mat_vals = [shear_modulus, poisson_ratio, kappa, alpha_biot]
        f.write(" " + "  ".join(_fmt_real(v) for v in mat_vals) + "\n")

        # 4. Coordenadas (X, Y) dos NP pontos extremos do contorno
        for x_pt, y_pt in boundary_coords:
            f.write(f" {_fmt_real(x_pt, force_dot=True)}  {_fmt_real(y_pt, force_dot=True)}\n")

        # 5. Matriz de conectividade dos NE elementos (1-based)
        for n1, n2 in connectivity:
            f.write(f" {n1} {n2}\n")

        # 6. Condições de contorno mecânicas (reais: 0 = u_i, 1 = t_i)
        for i in range(num_elements):
            kx = int(tbcs[i, 0])
            ky = int(tbcs[i, 1])
            bcx = _fmt_real(vbcs[i, 0], force_dot=True)
            bcy = _fmt_real(vbcs[i, 1], force_dot=True)
            f.write(f" {kx}  {bcx}    {ky}  {bcy}\n")

        # 7. Condições de contorno hidráulicas de Darcy (reais: 0 = p, 1 = q_n)
        for i in range(num_elements):
            kp_code = int(tbcs[i, 2])
            bcp = _fmt_real(vbcs[i, 2], force_dot=True)
            f.write(f" {kp_code}  {bcp}\n")

        # 8. Coordenadas dos pontos internos (se LN > 0)
        for cx, cy in ipts:
            f.write(f" {_fmt_real(cx, force_dot=True)}  {_fmt_real(cy, force_dot=True)}\n")

    print(
        f"Arquivo '{filename}' gerado com sucesso ({num_points} pontos extremos, "
        f"{num_elements} elementos constantes, {num_internal_points} pontos internos, iplane = {iplane})!"
    )


if __name__ == "__main__":
    inp_data = input_data.input_data()

    # Gera ou atualiza automaticamente o arquivo .msh caso o .geo seja mais recente
    _stem = inp_data['file_name'][:-4] if inp_data['file_name'].endswith(('.geo', '.msh')) else inp_data['file_name']
    _geo_path = Path(f"{_stem}.geo")
    _msh_path = Path(f"{_stem}.msh")
    if _geo_path.exists() and (not _msh_path.exists() or _geo_path.stat().st_mtime > _msh_path.stat().st_mtime):
        import gen_mesh
        gen_mesh.generate_mesh(_stem)

    computed_data = compute_inodes(inp_data['file_name'], inp_data['bound_cond'])
    node_med, normal = comp_node_and_normal(computed_data['elements'], computed_data['coordinates'])
    type_bcs, val_bcs = mount_bcs(computed_data['segments'], computed_data['bc_info'])

    int_points = np.asarray(inp_data.get('int_points', []), dtype=float)
    print(f"Elementos constantes no contorno : {computed_data['elements'].shape[0]}")
    print(f"Pontos internos para avaliação   : {len(int_points)}")

    show_problem(
        node_med,
        normal,
        computed_data['coordinates'],
        computed_data['elements'],
        type_bcs,
        val_bcs,
        computed_data['tri_elements'],
        int_points=int_points,
        output_file='malha_cc.png',
    )

    input_dat_name = inp_data.get('dat_file', 'porostatic2d.dat')
    create_poroelastic_input_file(
        input_dat_name,
        inp_data,
        computed_data_arg=computed_data,
        type_bcs_arg=type_bcs,
        val_bcs_arg=val_bcs,
    )
