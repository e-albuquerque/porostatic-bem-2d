# Fluxograma didático do programa POROSTATIC (Fortran 2008)
import os
import graphviz

msys_bin = r"C:\msys64\ucrt64\bin"
if os.path.isdir(msys_bin) and msys_bin.lower() not in os.environ.get("PATH", "").lower():
    os.environ["PATH"] = os.environ.get("PATH", "") + os.pathsep + msys_bin

dot = graphviz.Digraph(comment='Flowchart 2D Linear Poroelastostatics BEM', format='png')
dot.attr(rankdir='LR', compound='true', dpi='300')

node_attr = {
    'shape': 'box',
    'style': 'filled,rounded',
    'fillcolor': '#d4edda',
    'color': '#c3e6cb',
    'fontname': 'sans-serif',
    'fontsize': '10',
}
oval_attr = {
    'shape': 'ellipse',
    'style': 'filled',
    'fillcolor': '#e8e8ff',
    'color': '#c3c6d8',
    'fontname': 'sans-serif',
}
file_attr = {
    'shape': 'parallelogram',
    'style': 'filled',
    'fillcolor': '#fff3cd',
    'color': '#ffeeba',
    'fontname': 'sans-serif',
    'fontsize': '10',
}

dot.node('AA', 'BEGIN', **oval_attr)
dot.node('G', 'END', **oval_attr)

with dot.subgraph(name='cluster_main') as c:
    c.attr(
        label='PROGRAM POROSTATIC (Fortran 2008 + OpenMP + LAPACK DGESV)',
        fontname='sans-serif',
        style='dashed,rounded',
        color='gray',
        bgcolor='#fafafa',
    )
    c.node('BB', 'porostatic2d.dat', **file_attr)
    c.node('B', 'read_and_echo_input +\ninit_material_constants\n(Plane Strain / Plane Stress)', **node_attr)
    c.node('GEO', 'compute_boundary_geometry\n(xm, ym, normal, L_scale)', **node_attr)
    c.node('C', 'assemble_gh_matrices (OpenMP)\n(Kelvin + Darcy/Laplace + Biot)', **node_attr)
    c.node('BC', 'apply_boundary_conditions\n(Physical Column Scaling)', **node_attr)
    c.node('D', 'solve_poroelastic_system\n(Equilibration + RBM + DGESV)', **node_attr)
    c.node('E', 'recover_boundary_and_internal\n(u, p, t, q_n, q_i, sigma_ij)', **node_attr)
    c.node('F', 'write_full_report +\nwrite_tabular_results', **node_attr)
    c.node('FF', 'saidaPoroEstatica.dat\nbound_results.dat\nintern_results.dat', **file_attr)

    c.edge('BB', 'B')
    c.edge('B', 'GEO')
    c.edge('GEO', 'C')
    c.edge('C', 'BC')
    c.edge('BC', 'D')
    c.edge('D', 'E')
    c.edge('E', 'F')
    c.edge('F', 'FF')

dot.edge('AA', 'BB', lhead='cluster_main')
dot.edge('FF', 'G', ltail='cluster_main')

with dot.subgraph(name='cluster_legend') as leg:
    leg.attr(label='Legend', fontname='sans-serif', color='black', style='solid', bgcolor='#ffffff')
    leg.node('leg_se', 'Start / End', **oval_attr)
    leg.node('leg_sub', 'Module Subroutine', **node_attr)
    leg.node('leg_file', 'Data / File', **file_attr)
    leg.edge('leg_se', 'leg_sub', style='invis')
    leg.edge('leg_sub', 'leg_file', style='invis')

dot.render('diagrama_graphviz', format='png', cleanup=True)
print("O diagrama foi exportado com sucesso como 'diagrama_graphviz.png'!")
