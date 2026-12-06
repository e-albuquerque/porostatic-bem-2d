import numpy as np


def input_data():
    """
    Define os dados de entrada do problema padrão de validação de Poroelastoestática
    Linear 2D de Biot pelo Método dos Elementos de Contorno (regime estacionário,
    elementos constantes, formulação puramente de contorno sem integrais de domínio):

    Cilindro espesso vazado / poço circular (anel a <= r <= b, domínio multiplamente
    conexo com cavidade interna) em estado plano de deformação (iplane = 1), livre de
    trações mecânicas totais nas faces interna e externa e submetido a poropressões
    estacionárias distintas p_a (face interna pressurizada) e p_b (face externa drenada),
    possuindo solução analítica exata fechada de Darcy-Biot-Lamé (Rice & Cleary, 1976;
    Detournay & Cheng, 1993; Cheng, 2016).
    """
    title = 'THICK HOLLOW CYLINDER / WELLBORE UNDER RADIAL PORE PRESSURE (PLANE STRAIN)'
    file_name = 'cilindro'
    dat_file = 'porostatic2d.dat'

    # Geometria e poropressões prescritas do cilindro/poço vazado (a <= r <= b)
    a = 1.0       # Raio interno da cavidade / poço [m]
    b = 2.0       # Raio externo do cilindro poroso [m]
    p_a = 10.0    # Poropressão na parede interna r = a [MPa]
    p_b = 0.0     # Poropressão na face externa drenada r = b [MPa]

    # Flag do modelo plano 2D:
    #   1 = Estado Plano de Deformação (eps_33 = 0)
    #   2 = Estado Plano de Tensão     (sigma_33 = 0)
    iplane = 1

    # Propriedades físicas isotrópicas típicas de rocha porosa (arenito de Berea,
    # sistema coerente de unidades: m, MPa, s => deslocamento em m e fluxo em m/s)
    G = 6000.0            # Módulo de cisalhamento drenado G (mu) [MPa]
    nu = 0.20             # Coeficiente de Poisson drenado (nu) [-]
    E = 2.0 * G * (1.0 + nu)  # Módulo de Young drenado E = 14400 MPa (14.4 GPa)
    kappa = 1.0e-4        # Permeabilidade hidráulica de Darcy k/mu_f [m^2/(MPa*s)]
    alpha_biot = 0.80     # Coeficiente de tensão efetiva de Biot (alpha) [-]

    # Constantes constitutivas efetivas 2D (idênticas às calculadas em porostatic.f90)
    if iplane == 1:
        nu_eff = nu
        alpha_eff = alpha_biot
    elif iplane == 2:
        nu_eff = nu / (1.0 + nu)
        alpha_eff = ((1.0 - 2.0 * nu) / (1.0 - nu)) * alpha_biot
    else:
        raise ValueError("iplane deve ser 1 (deformação plana) ou 2 (tensão plana).")

    lam_eff = 2.0 * G * nu_eff / (1.0 - 2.0 * nu_eff)
    p_mod_eff = lam_eff + 2.0 * G
    beta_eff = alpha_eff / p_mod_eff
    eta_eff = G * beta_eff

    # Condições de contorno poroelásticas estacionárias (valores escalares reais):
    #   type_x / type_y : 0 = deslocamento prescrito (u1, u2), 1 = tração total prescrita (t1, t2)
    #   type_p          : 0 = poropressão prescrita (p),       1 = fluxo normal de Darcy (qn)
    bound_cond = {
        'inner': {
            'type_x': 1, 'value_x': 0.0,
            'type_y': 1, 'value_y': 0.0,
            'type_p': 0, 'value_p': p_a,
        },
        'outer': {
            'type_x': 1, 'value_x': 0.0,
            'type_y': 1, 'value_y': 0.0,
            'type_p': 0, 'value_p': p_b,
        },
    }

    # Pontos internos ao longo de um raio oblíquo (phi = 30 graus), respeitando o
    # afastamento clássico d >= L_elem do contorno para tensões fortemente singulares no MEC
    phi_ray = np.deg2rad(30.0)
    r_pts = np.linspace(a + 0.12 * (b - a), b - 0.12 * (b - a), 19)
    int_points = np.column_stack([r_pts * np.cos(phi_ray), r_pts * np.sin(phi_ray)]).tolist()

    # Ativa/desativa comparação com a solução analítica fechada do cilindro vazado em posproc.py
    compare_analytical = True

    return {
        'title': title,
        'file_name': file_name,
        'dat_file': dat_file,
        'iplane': iplane,
        'G': G,
        'nu': nu,
        'E': E,
        'kappa': kappa,
        'alpha_biot': alpha_biot,
        'nu_eff': nu_eff,
        'alpha_eff': alpha_eff,
        'lam_eff': lam_eff,
        'p_mod_eff': p_mod_eff,
        'eta_eff': eta_eff,
        'beta_eff': beta_eff,
        'bound_cond': bound_cond,
        'int_points': int_points,
        'a': a,
        'b': b,
        'p_a': p_a,
        'p_b': p_b,
        'phi_ray_deg': 30.0,
        'compare_analytical': compare_analytical,
    }


if __name__ == "__main__":
    d = input_data()
    plane_label = "Estado Plano de Deformação (iplane=1)" if d['iplane'] == 1 else "Estado Plano de Tensão (iplane=2)"
    print(f"Título              : {d['title']}")
    print(f"Arquivo de malha    : {d['file_name']}.msh -> Entrada BEM: {d['dat_file']}")
    print(f"Modelo constitutivo : {plane_label}")
    print(f"Curvas físicas      : {list(d['bound_cond'].keys())}")
    print(
        f"Material            : G = {d['G']:.1f}, nu = {d['nu']:.3f}, E = {d['E']:.1f}, "
        f"kappa = {d['kappa']:.2e}, alpha_biot = {d['alpha_biot']:.3f}"
    )
    print(
        f"Constantes efetivas : lambda_eff = {d['lam_eff']:.2f} | alpha_eff = {d['alpha_eff']:.4f} | "
        f"eta_eff = {d['eta_eff']:.4f} | beta_eff = {d['beta_eff']:.4e}"
    )
    print(f"Pontos internos     : {len(d['int_points'])} pontos")
