from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import input_data


def analytical_hollow_cylinder(r_vals, params, phi_vals=None):
    """
    Solução analítica exata fechada de Poroelastoestática Linear 2D (Biot, 1941;
    Rice & Cleary, 1976; Detournay & Cheng, 1993; Cheng, 2016, Cap. 5 e Cap. 7)
    para o cilindro espesso vazado / poço circular (anel a <= r <= b) livre de
    trações mecânicas totais nas faces interna e externa (sigma_rr(a) = sigma_rr(b) = 0)
    e submetido às poropressões estacionárias p_a (em r = a) e p_b (em r = b),
    válida tanto para Estado Plano de Deformação (iplane = 1) quanto para Estado
    Plano de Tensão (iplane = 2).

    Retorna dicionário com:
      - p            : poropressão estacionária p(r)
      - q_r          : fluxo radial de fluido de Darcy q_r(r) = -kappa * dp/dr
      - u_r          : deslocamento radial do esqueleto sólido u_r(r)
      - sigma_rr     : tensão poroelástica total radial sigma_rr(r)
      - sigma_tt     : tensão poroelástica total circunferencial sigma_tt(r)
      - sigma_eff_rr : tensão efetiva de Biot radial sigma'_rr(r) = sigma_rr + alpha_eff * p
      - sigma_eff_tt : tensão efetiva de Biot circunferencial sigma'_tt(r) = sigma_tt + alpha_eff * p
      e, caso phi_vals seja informado, também as componentes cartesianas exatas
      (u1, u2, q1, q2, sigma11, sigma22, sigma12).
    """
    a = float(params['a'])
    b = float(params['b'])
    p_a = float(params['p_a'])
    p_b = float(params['p_b'])
    G = float(params['G'])
    nu = float(params['nu'])
    kappa = float(params['kappa'])
    alpha_biot = float(params['alpha_biot'])
    iplane = int(params.get('iplane', 1))

    if iplane == 1:
        nu_eff = nu
        alpha_eff = alpha_biot
    else:
        nu_eff = nu / (1.0 + nu)
        alpha_eff = ((1.0 - 2.0 * nu) / (1.0 - nu)) * alpha_biot

    lam_eff = 2.0 * G * nu_eff / (1.0 - 2.0 * nu_eff)
    p_mod_eff = lam_eff + 2.0 * G
    beta_eff = alpha_eff / p_mod_eff
    eta_eff = G * beta_eff

    dp_val = p_a - p_b
    ln_ba = np.log(b / a)
    b2_m_a2 = b * b - a * a

    r = np.asarray(r_vals, dtype=float)
    ln_br = np.log(b / r)

    # 1. Fluxo estacionário radial logarítmico de Darcy (kappa * nabla^2 p = 0)
    p = p_b + dp_val * (ln_br / ln_ba)
    q_r = kappa * dp_val / (r * ln_ba)

    # 2. Integral radial de poropressão I_p(r) = int_a^r p(rho) * rho d(rho)
    int_r = (
        0.5 * (r * r - a * a) * p_b
        + (dp_val / ln_ba) * (0.5 * r * r * ln_br - 0.5 * a * a * ln_ba + 0.25 * (r * r - a * a))
    )
    int_b = 0.5 * b2_m_a2 * p_b + dp_val * (0.25 * b2_m_a2 / ln_ba - 0.5 * a * a)

    # 3. Deslocamento radial exato do esqueleto sólido u_r(r)
    u_r = beta_eff * (
        int_r / r + (((1.0 - 2.0 * nu_eff) * r + (a * a) / r) / b2_m_a2) * int_b
    )

    # 4. Tensões totais autoequilibradas induzidas por infiltração radial (Biot-Lamé)
    sigma_rr = -eta_eff * dp_val * (
        (ln_br / ln_ba) - (a * a / b2_m_a2) * ((b * b) / (r * r) - 1.0)
    )
    sigma_tt = -eta_eff * dp_val * (
        ((ln_br - 1.0) / ln_ba) + (a * a / b2_m_a2) * ((b * b) / (r * r) + 1.0)
    )

    # 5. Tensões efetivas de Terzaghi-Biot: sigma'_{ij} = sigma_{ij} + alpha_eff * p * delta_{ij}
    sigma_eff_rr = sigma_rr + alpha_eff * p
    sigma_eff_tt = sigma_tt + alpha_eff * p

    out = {
        'p': p,
        'q_r': q_r,
        'u_r': u_r,
        'sigma_rr': sigma_rr,
        'sigma_tt': sigma_tt,
        'sigma_eff_rr': sigma_eff_rr,
        'sigma_eff_tt': sigma_eff_tt,
        'alpha_eff': alpha_eff,
    }

    if phi_vals is not None:
        phi = np.asarray(phi_vals, dtype=float)
        c = np.cos(phi)
        s = np.sin(phi)
        out['u1'] = u_r * c
        out['u2'] = u_r * s
        out['q1'] = q_r * c
        out['q2'] = q_r * s
        out['sigma11'] = sigma_rr * c * c + sigma_tt * s * s
        out['sigma22'] = sigma_rr * s * s + sigma_tt * c * c
        out['sigma12'] = (sigma_rr - sigma_tt) * s * c

    return out


def plot_general_results(bnd, intr, out_png='campos_poroelasticos.png'):
    """
    Gera um painel geral 2x2 válido para QUALQUER geometria 2D analisada pelo
    POROSTATIC (placas porosas, poços, cavidades, domínios com furos, estado plano
    de deformação ou de tensão).
    """
    elem_id = bnd[:, 0]
    xm, ym = bnd[:, 1], bnd[:, 2]
    u1, u2, p_b = bnd[:, 6], bnd[:, 7], bnd[:, 8]
    t1, t2, qn = bnd[:, 9], bnd[:, 10], bnd[:, 11]
    u_mag = np.hypot(u1, u2)

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))

    # (a) Configuração indeformada vs deformada ampliada no contorno, colorida por poropressão p
    span = max(np.ptp(xm), np.ptp(ym), 1e-6)
    max_u = max(np.max(u_mag), 1e-15)
    scale_def = 0.11 * span / max_u
    x_def = xm + scale_def * u1
    y_def = ym + scale_def * u2

    axes[0, 0].scatter(xm, ym, s=14, color='silver', label='Contorno indeformado', zorder=2)
    sc = axes[0, 0].scatter(
        x_def, y_def,
        c=p_b, cmap='YlGnBu', s=28, edgecolors='k', linewidths=0.3,
        label=f'Deformado ({scale_def:.0f}x)', zorder=4
    )
    if intr.size > 0:
        sc_in = axes[0, 0].scatter(
            intr[:, 1], intr[:, 2], c=intr[:, 5], cmap='YlGnBu',
            vmin=min(np.min(p_b), np.min(intr[:, 5])),
            vmax=max(np.max(p_b), np.max(intr[:, 5])),
            marker='o', s=24, edgecolors='k', linewidths=0.25, alpha=0.92, zorder=3
        )
        sc = sc_in
        q_mag = np.hypot(intr[:, 6], intr[:, 7])
        q_max = max(np.max(q_mag), 1e-15)
        q_scale = 0.08 * span / q_max
        axes[0, 0].quiver(
            intr[:, 1], intr[:, 2], intr[:, 6] * q_scale, intr[:, 7] * q_scale,
            color='crimson', angles='xy', scale_units='xy', scale=1.0,
            width=0.0032, label=r'Fluxo de Darcy $\mathbf{q}$', zorder=5
        )
    cb = fig.colorbar(sc, ax=axes[0, 0], fraction=0.046, pad=0.04)
    cb.set_label(r'Poropressão $p$ [MPa]')
    x_all = np.concatenate([xm, x_def])
    y_all = np.concatenate([ym, y_def])
    dx_a = max(np.ptp(x_all), 1e-6)
    dy_a = max(np.ptp(y_all), 1e-6)
    axes[0, 0].set_aspect('equal')
    axes[0, 0].set_xlim(np.min(x_all) - 0.10 * dx_a, np.max(x_all) + 0.10 * dx_a)
    axes[0, 0].set_ylim(np.min(y_all) - 0.10 * dy_a, np.max(y_all) + 0.28 * dy_a)
    axes[0, 0].set_xlabel('$x_1$ [m]')
    axes[0, 0].set_ylabel('$x_2$ [m]')
    axes[0, 0].set_title('Contorno Deformado, Poropressão e Fluxo de Darcy')
    axes[0, 0].grid(True, linestyle='--', alpha=0.4)
    axes[0, 0].legend(loc='upper right', fontsize=8.2, frameon=True)

    # (b) Deslocamentos mecânicos no contorno por elemento
    axes[0, 1].plot(elem_id, 1e3 * u1, 'o-', ms=2.8, lw=1.2, label='$u_1$')
    axes[0, 1].plot(elem_id, 1e3 * u2, 's-', ms=2.8, lw=1.2, label='$u_2$')
    axes[0, 1].plot(elem_id, 1e3 * u_mag, 'k--', lw=1.4, label=r'$\|\mathbf{u}\|$')
    u_mm_min = 1e3 * min(np.min(u1), np.min(u2))
    u_mm_max = 1e3 * np.max(u_mag)
    u_span = max(u_mm_max - u_mm_min, 1e-9)
    axes[0, 1].set_ylim(u_mm_min - 0.08 * u_span, u_mm_max + 0.22 * u_span)
    axes[0, 1].set_xlabel('Índice do elemento de contorno')
    axes[0, 1].set_ylabel(r'Deslocamento $[\times 10^{-3}\;\mathrm{m}]$')
    axes[0, 1].set_title('Deslocamentos do Esqueleto Sólido no Contorno')
    axes[0, 1].grid(True, linestyle='--', alpha=0.45)
    axes[0, 1].legend(loc='upper right', ncol=3, fontsize=8.5, frameon=True)

    # (c) Poropressão e fluxo normal de Darcy no contorno
    ax_c1 = axes[1, 0]
    ax_c2 = ax_c1.twinx()
    l1 = ax_c1.plot(elem_id, p_b, 'o-', color='teal', ms=2.8, lw=1.2, label=r'$p$ no contorno')
    l2 = ax_c2.plot(elem_id, 1e3 * qn, 'd-', color='crimson', ms=2.8, lw=1.2, label=r'$q_n = -\kappa\,\partial p/\partial n$')
    p_span = max(np.ptp(p_b), 1e-6)
    qn_mm = 1e3 * qn
    qn_span = max(np.ptp(qn_mm), 1e-6)
    ax_c1.set_ylim(np.min(p_b) - 0.10 * p_span, np.max(p_b) + 0.26 * p_span)
    ax_c2.set_ylim(np.min(qn_mm) - 0.10 * qn_span, np.max(qn_mm) + 0.26 * qn_span)
    ax_c1.set_xlabel('Índice do elemento de contorno')
    ax_c1.set_ylabel(r'Poropressão $p$ [MPa]', color='teal')
    ax_c2.set_ylabel(r'Fluxo normal externo $q_n\; [\times 10^{-3}\;\mathrm{m/s}]$', color='crimson')
    ax_c1.set_title('Poropressão e Fluxo Normal de Darcy no Contorno')
    ax_c1.grid(True, linestyle='--', alpha=0.45)
    lines = l1 + l2
    ax_c1.legend(lines, [ln.get_label() for ln in lines], loc='upper left', ncol=2, fontsize=8.5, frameon=True)

    # (d) Tensões poroelásticas totais nos pontos internos (ou trações no contorno caso LN == 0)
    if intr.size > 0:
        pt_id = intr[:, 0]
        s11, s22, s12 = intr[:, 8], intr[:, 9], intr[:, 10]
        axes[1, 1].plot(pt_id, s11, 'o-', ms=4.0, lw=1.4, label=r'$\sigma_{11}$')
        axes[1, 1].plot(pt_id, s22, 's-', ms=4.0, lw=1.4, label=r'$\sigma_{22}$')
        axes[1, 1].plot(pt_id, s12, '^-', ms=4.0, lw=1.4, label=r'$\sigma_{12}$')
        axes[1, 1].axhline(0.0, color='gray', lw=0.8, ls=':')
        axes[1, 1].set_xlabel('Índice do ponto interno')
        axes[1, 1].set_ylabel('Tensão poroelástica total [MPa]')
        axes[1, 1].set_title('Tensor de Tensões Totais nos Pontos Internos')
    else:
        axes[1, 1].plot(elem_id, t1, 'o-', ms=3.2, lw=1.3, label='$t_1$')
        axes[1, 1].plot(elem_id, t2, 's-', ms=3.2, lw=1.3, label='$t_2$')
        axes[1, 1].set_xlabel('Índice do elemento de contorno')
        axes[1, 1].set_ylabel('Tração total [MPa]')
        axes[1, 1].set_title('Trações Poroelásticas Totais no Contorno')
    axes[1, 1].grid(True, linestyle='--', alpha=0.45)
    axes[1, 1].legend(loc='best', frameon=True)

    fig.tight_layout(pad=2.0)
    fig.savefig(out_png, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"Figura geral de campos no contorno e domínio salva em '{out_png}'!")


def plot_hollow_cylinder_validation(bnd, intr, inp_data, out_png='validacao_cilindro_2d.png'):
    """
    Compara os resultados numéricos 2D do MEC (contorno + pontos internos) com a
    solução analítica exata fechada de Darcy-Biot-Lamé para o cilindro/poço vazado.
    """
    a = float(inp_data['a'])
    b = float(inp_data['b'])
    phi_ray = np.deg2rad(float(inp_data.get('phi_ray_deg', 30.0)))

    r_fine = np.linspace(a, b, 400)
    exact_fine = analytical_hollow_cylinder(r_fine, inp_data, phi_vals=np.full_like(r_fine, phi_ray))
    alpha_eff = exact_fine['alpha_eff']

    # Grandezas radiais no contorno (r = a e r = b)
    xb, yb = bnd[:, 1], bnd[:, 2]
    rb = np.hypot(xb, yb)
    phib = np.arctan2(yb, xb)
    ur_bnd = bnd[:, 6] * np.cos(phib) + bnd[:, 7] * np.sin(phib)
    p_bnd = bnd[:, 8]
    # Como n = -e_r em r=a e n = +e_r em r=b, tem-se q_r = q_n * sign(n . e_r)
    ner_bnd = bnd[:, 3] * np.cos(phib) + bnd[:, 4] * np.sin(phib)
    qr_bnd = bnd[:, 11] * np.sign(ner_bnd)

    exact_bnd = analytical_hollow_cylinder(rb, inp_data, phi_vals=phib)
    err_ur_bnd = np.linalg.norm(ur_bnd - exact_bnd['u_r']) / np.linalg.norm(exact_bnd['u_r'])
    err_qr_bnd = np.linalg.norm(qr_bnd - exact_bnd['q_r']) / np.linalg.norm(exact_bnd['q_r'])

    # Grandezas nos pontos internos
    xi, yi = intr[:, 1], intr[:, 2]
    ri = np.hypot(xi, yi)
    phii = np.arctan2(yi, xi)
    ci, si = np.cos(phii), np.sin(phii)

    u1_i, u2_i, p_i = intr[:, 3], intr[:, 4], intr[:, 5]
    q1_i, q2_i = intr[:, 6], intr[:, 7]
    s11_i, s22_i, s12_i = intr[:, 8], intr[:, 9], intr[:, 10]

    ur_int = u1_i * ci + u2_i * si
    qr_int = q1_i * ci + q2_i * si
    srr_int = s11_i * ci * ci + s22_i * si * si + 2.0 * s12_i * si * ci
    stt_int = s11_i * si * si + s22_i * ci * ci - 2.0 * s12_i * si * ci
    stt_eff_int = stt_int + alpha_eff * p_i

    exact_int = analytical_hollow_cylinder(ri, inp_data, phi_vals=phii)

    err_p = np.linalg.norm(p_i - exact_int['p']) / np.linalg.norm(exact_int['p'])
    err_qr_int = np.linalg.norm(qr_int - exact_int['q_r']) / np.linalg.norm(exact_int['q_r'])
    err_ur_int = np.linalg.norm(ur_int - exact_int['u_r']) / np.linalg.norm(exact_int['u_r'])
    err_srr = np.linalg.norm(srr_int - exact_int['sigma_rr']) / np.linalg.norm(exact_int['sigma_tt'])
    err_stt = np.linalg.norm(stt_int - exact_int['sigma_tt']) / np.linalg.norm(exact_int['sigma_tt'])

    inner_mask = rb < 0.5 * (a + b)
    outer_mask = ~inner_mask
    n_in = int(np.sum(inner_mask))
    n_out = int(np.sum(outer_mask))
    n_tot = len(rb)
    print("==========================================================================")
    print(" VALIDAÇÃO ANALÍTICA 2D — CILINDRO/POÇO POROSO VAZADO (DARCY-BIOT-LAMÉ)")
    print("==========================================================================")
    print(f"  Erro L2 relativo u_r no contorno ({n_tot} nós) : {100.0 * err_ur_bnd:.4f}%")
    print(f"  Erro L2 relativo q_r no contorno ({n_tot} nós) : {100.0 * err_qr_bnd:.4f}%")
    print(f"  Erro L2 relativo p(r) interno              : {100.0 * err_p:.4f}%")
    print(f"  Erro L2 relativo q_r(r) interno            : {100.0 * err_qr_int:.4f}%")
    print(f"  Erro L2 relativo u_r(r) interno            : {100.0 * err_ur_int:.4f}%")
    print(f"  Erro L2 normalizado sigma_rr(r) interno    : {100.0 * err_srr:.4f}%")
    print(f"  Erro L2 relativo sigma_tt(r) interno       : {100.0 * err_stt:.4f}%")
    print("==========================================================================")

    fig, axes = plt.subplots(2, 3, figsize=(16.2, 9.8))

    # (a) Poropressão estacionária p(r)
    axes[0, 0].plot(r_fine, exact_fine['p'], 'k-', lw=1.9, label='Analítica Exata (Darcy)')
    axes[0, 0].plot(ri, p_i, 'ro', ms=5.2, mfc='none', mew=1.4, label='MEC 2D (pontos internos)')
    axes[0, 0].plot(
        [np.mean(rb[inner_mask]), np.mean(rb[outer_mask])],
        [np.mean(p_bnd[inner_mask]), np.mean(p_bnd[outer_mask])],
        'bs', ms=6.0, label='CC prescrita ($r=a, b$)'
    )
    axes[0, 0].set_xlabel('Raio $r$ [m]')
    axes[0, 0].set_ylabel(r'Poropressão $p(r)$ [MPa]')
    axes[0, 0].set_title(r'(a) Perfil Logarítmico de Poropressão $p(r)$')
    axes[0, 0].grid(True, linestyle='--', alpha=0.45)
    axes[0, 0].legend(loc='best', fontsize=8.5, frameon=True)

    # (b) Fluxo radial de fluido de Darcy q_r(r)
    axes[0, 1].plot(
        r_fine, 1e3 * exact_fine['q_r'], 'navy', lw=1.9,
        label=r'Analítica Exata ($\kappa \Delta p / (r \ln(b/a))$)'
    )
    axes[0, 1].plot(ri, 1e3 * qr_int, 'ro', ms=5.2, mfc='none', mew=1.4, label='MEC 2D (pontos internos)')
    axes[0, 1].plot(
        [np.mean(rb[inner_mask]), np.mean(rb[outer_mask])],
        [1e3 * np.mean(qr_bnd[inner_mask]), 1e3 * np.mean(qr_bnd[outer_mask])],
        'g^', ms=7.0, label=r'MEC 2D ($\pm q_n$ no contorno)'
    )
    axes[0, 1].set_xlabel('Raio $r$ [m]')
    axes[0, 1].set_ylabel(r'Fluxo radial $q_r(r)\; [\times 10^{-3}\;\mathrm{m/s}]$')
    axes[0, 1].set_title(r'(b) Fluxo Radial Estacionário de Darcy $q_r(r)$')
    axes[0, 1].grid(True, linestyle='--', alpha=0.45)
    axes[0, 1].legend(loc='best', fontsize=8.5, frameon=True)

    # (c) Deslocamento radial u_r(r) (em milímetros / 10^-3 m)
    axes[0, 2].plot(r_fine, 1e3 * exact_fine['u_r'], 'k-', lw=1.9, label='Analítica Exata (Biot-Lamé)')
    axes[0, 2].plot(ri, 1e3 * ur_int, 'ro', ms=5.2, mfc='none', mew=1.4, label='MEC 2D (pontos internos)')
    axes[0, 2].plot(
        [np.mean(rb[inner_mask]), np.mean(rb[outer_mask])],
        [1e3 * np.mean(ur_bnd[inner_mask]), 1e3 * np.mean(ur_bnd[outer_mask])],
        'bs', ms=6.5, label='MEC 2D (média nos contornos)'
    )
    axes[0, 2].set_xlabel('Raio $r$ [m]')
    axes[0, 2].set_ylabel(r'Deslocamento radial $u_r(r)\; [\times 10^{-3}\;\mathrm{m}]$')
    axes[0, 2].set_title(r'(c) Deslocamento Poroelástico Radial $u_r(r)$')
    axes[0, 2].grid(True, linestyle='--', alpha=0.45)
    axes[0, 2].legend(loc='best', fontsize=8.5, frameon=True)

    # (d) Tensões polares totais sigma_rr, sigma_tt e tensão efetiva circunferencial sigma'_tt
    axes[1, 0].plot(r_fine, exact_fine['sigma_rr'], 'b-', lw=1.9, label=r'$\sigma_{rr}$ Total Analítica')
    axes[1, 0].plot(ri, srr_int, 'bo', ms=5.0, mfc='none', mew=1.3, label=r'$\sigma_{rr}$ Total MEC 2D')
    axes[1, 0].plot(r_fine, exact_fine['sigma_tt'], 'r-', lw=1.9, label=r'$\sigma_{\theta\theta}$ Total Analítica')
    axes[1, 0].plot(ri, stt_int, 'rs', ms=5.0, mfc='none', mew=1.3, label=r'$\sigma_{\theta\theta}$ Total MEC 2D')
    axes[1, 0].plot(
        r_fine, exact_fine['sigma_eff_tt'], '--', color='darkgreen', lw=1.7,
        label=r"$\sigma'_{\theta\theta} = \sigma_{\theta\theta} + \alpha_{\mathrm{eff}} p$ Analítica"
    )
    axes[1, 0].plot(
        ri, stt_eff_int, 'd', color='darkgreen', ms=5.0, mfc='none', mew=1.3,
        label=r"$\sigma'_{\theta\theta}$ Efetiva MEC 2D"
    )
    axes[1, 0].axhline(0.0, color='gray', lw=0.8, ls=':')
    axes[1, 0].set_xlabel('Raio $r$ [m]')
    axes[1, 0].set_ylabel('Tensão [MPa]')
    axes[1, 0].set_title(r"(d) Tensões Totais $\sigma_{rr}, \sigma_{\theta\theta}$ e Efetiva $\sigma'_{\theta\theta}$")
    axes[1, 0].grid(True, linestyle='--', alpha=0.45)
    axes[1, 0].legend(loc='best', fontsize=7.8, frameon=True)

    # (e) Componentes cartesianas sigma_11, sigma_22, sigma_12 ao longo de phi = 30 graus
    axes[1, 1].plot(r_fine, exact_fine['sigma11'], '-', color='tab:purple', lw=1.8, label=r'$\sigma_{11}$ Analítica')
    axes[1, 1].plot(ri, s11_i, 'o', color='tab:purple', ms=5.0, mfc='none', mew=1.3, label=r'$\sigma_{11}$ MEC 2D')
    axes[1, 1].plot(r_fine, exact_fine['sigma22'], '-', color='tab:green', lw=1.8, label=r'$\sigma_{22}$ Analítica')
    axes[1, 1].plot(ri, s22_i, 's', color='tab:green', ms=5.0, mfc='none', mew=1.3, label=r'$\sigma_{22}$ MEC 2D')
    axes[1, 1].plot(r_fine, exact_fine['sigma12'], '-', color='tab:orange', lw=1.8, label=r'$\sigma_{12}$ Analítica')
    axes[1, 1].plot(ri, s12_i, '^', color='tab:orange', ms=5.2, mfc='none', mew=1.3, label=r'$\sigma_{12}$ MEC 2D')
    axes[1, 1].axhline(0.0, color='gray', lw=0.8, ls=':')
    axes[1, 1].set_xlabel(r'Raio $r$ [m] ($\varphi = 30^\circ$)')
    axes[1, 1].set_ylabel('Tensão cartesiana total [MPa]')
    axes[1, 1].set_title(r'(e) Componentes Cartesianas $\sigma_{11}, \sigma_{22}, \sigma_{12}$ ($\varphi = 30^\circ$)')
    axes[1, 1].grid(True, linestyle='--', alpha=0.45)
    axes[1, 1].legend(loc='best', fontsize=8.0, ncol=2, frameon=True)

    # (f) Verificação de isotropia circunferencial de u_r nos nós de contorno (r=a e r=b)
    phi_deg_b = np.rad2deg(np.mod(phib, 2.0 * np.pi))
    order_in = np.argsort(phi_deg_b[inner_mask])
    order_out = np.argsort(phi_deg_b[outer_mask])
    ur_exact_a = analytical_hollow_cylinder(np.array([a]), inp_data)['u_r'][0]
    ur_exact_b = analytical_hollow_cylinder(np.array([b]), inp_data)['u_r'][0]

    axes[1, 2].axhline(1e3 * ur_exact_a, color='crimson', lw=1.8, label=r'$u_r(a)$ Analítico')
    axes[1, 2].plot(
        phi_deg_b[inner_mask][order_in], 1e3 * ur_bnd[inner_mask][order_in],
        'o', color='crimson', ms=4.0, mfc='none', label=rf'$u_r(a)$ MEC ({n_in} nós)'
    )
    axes[1, 2].axhline(1e3 * ur_exact_b, color='royalblue', lw=1.8, label=r'$u_r(b)$ Analítico')
    axes[1, 2].plot(
        phi_deg_b[outer_mask][order_out], 1e3 * ur_bnd[outer_mask][order_out],
        's', color='royalblue', ms=4.0, mfc='none', label=rf'$u_r(b)$ MEC ({n_out} nós)'
    )
    axes[1, 2].set_xlim(0.0, 360.0)
    axes[1, 2].set_xlabel(r'Ângulo circunferencial $\varphi\; [^\circ]$')
    axes[1, 2].set_ylabel(r'Deslocamento radial $u_r\; [\times 10^{-3}\;\mathrm{m}]$')
    axes[1, 2].set_title(r'(f) Simetria Axial de $u_r$ nas Faces $r=a$ e $r=b$')
    axes[1, 2].grid(True, linestyle='--', alpha=0.45)
    axes[1, 2].legend(loc='best', fontsize=8.3, frameon=True)

    fig.tight_layout(pad=1.8)
    fig.savefig(out_png, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"Figura de validação analítica 2D salva em '{out_png}'!")


def main():
    inp_data = input_data.input_data()

    bnd_file = Path("bound_results.dat")
    int_file = Path("intern_results.dat")

    if not bnd_file.exists():
        raise FileNotFoundError(f"Arquivo '{bnd_file}' não encontrado. Execute o solver 'porostatic' primeiro.")

    bnd_data = np.atleast_2d(np.loadtxt(bnd_file, comments="#"))
    if int_file.exists():
        raw_int = np.loadtxt(int_file, comments="#")
        int_data = np.atleast_2d(raw_int) if raw_int.size > 0 else np.empty((0, 11))
    else:
        int_data = np.empty((0, 11))

    plot_general_results(bnd_data, int_data, out_png="campos_poroelasticos.png")

    has_cyl_keys = all(k in inp_data for k in ('a', 'b', 'p_a', 'p_b'))
    if inp_data.get('compare_analytical', False) and has_cyl_keys and int_data.size > 0:
        plot_hollow_cylinder_validation(bnd_data, int_data, inp_data, out_png="validacao_cilindro_2d.png")


if __name__ == "__main__":
    main()
