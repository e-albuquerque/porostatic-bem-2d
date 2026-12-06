!===============================================================================
! PROGRAMA: POROSTATIC (Versao Didatica em Fortran Moderno - Fortran 2008)
!
! Descricao:
!   Metodo dos Elementos de Contorno (MEC / BEM) com elementos constantes para
!   problemas bidimensionais (estado plano de deformacao e estado plano de
!   tensao) de Poroelastoestatica Linear de Biot em regime estacionario,
!   formulado puramente em variaveis reais de precisao dupla (real64) e livre
!   de integrais de dominio pela transformacao exata ao contorno analoga a de
!   Rizzo & Shippy (1977) / Cleary (1977) / Cheng & Detournay (1988).
!
! Referencias teoricas classicas:
!   - M. A. Biot (1941), "General theory of three-dimensional consolidation",
!     Journal of Applied Physics, 12(2), 155-164.
!   - J. R. Rice & M. P. Cleary (1976), "Some basic stress diffusion solutions
!     for fluid-saturated elastic porous media with compressible constituents",
!     Reviews of Geophysics and Space Physics, 14(2), 227-241.
!   - E. Detournay & A. H.-D. Cheng (1993), "Fundamentals of Poroelasticity",
!     in Comprehensive Rock Engineering, Vol. 2, Pergamon Press, pp. 113-171.
!   - A. H.-D. Cheng (2016), "Poroelasticity", Springer, Theory and Applications
!     of Transport in Porous Media, Vol. 27.
!   - F. J. Rizzo & D. J. Shippy (1977), "An advanced boundary integral equation
!     method for three-dimensional thermoelasticity", Int. J. Numer. Methods
!     Eng., 11(11), 1753-1768.
!   - C. A. Brebbia, J. C. F. Telles & L. C. Wrobel (1984), "Boundary Element
!     Techniques: Theory and Applications in Engineering", Springer-Verlag.
!
! Equacoes governantes estacionarias (sem forcas de corpo nem fontes internas):
!   1) Fluxo estacionario de Darcy / Laplace:
!        kappa * nabla^2 p = 0
!   2) Equilibrio poroelastico de Navier-Biot:
!        G * u_{i,jj} + (lambda_eff + G) * u_{j,ji} - alpha_eff * p_{,i} = 0
!   Relacao constitutiva poroelastica 2D (i, j = 1, 2; tracao > 0, p > 0):
!        sigma_{ij} = lambda_eff * u_{k,k} * delta_{ij}
!                   + G * (u_{i,j} + u_{j,i}) - alpha_eff * p * delta_{ij}
!        q_i        = -kappa * p_{,i}
!   Unificacao Estado Plano de Deformacao (IPLANE=1) / Tensao (IPLANE=2):
!     - IPLANE = 1 (deformacao plana, eps_33 = 0):
!         nu_eff    = nu
!         alpha_eff = alpha_biot
!     - IPLANE = 2 (tensao plana, sigma_33 = 0):
!         nu_eff    = nu / (1 + nu)
!         alpha_eff = ((1 - 2 * nu) / (1 - nu)) * alpha_biot
!     Em ambos os casos:
!         lambda_eff = 2 * G * nu_eff / (1 - 2 * nu_eff)
!         eta_eff    = ((1 - 2 * nu_eff) / (2 * (1 - nu_eff))) * alpha_eff
!         beta_eff   = alpha_eff / (lambda_eff + 2 * G) = eta_eff / G
!
! Formulacao do MEC Poroelastoestatico (3 graus de liberdade reais/elemento):
!   Para cada elemento constante j = 1..NE, associam-se:
!     - Variaveis primarias   u = [ u_1, u_2, p ]^T
!         u_1, u_2 : deslocamentos mecanicos do esqueleto solido em x_1 e x_2
!         p        : poropressao estacionaria do fluido intersticial
!     - Variaveis secundarias t = [ t_1, t_2, q_n ]^T
!         t_1, t_2 : tracoes poroelasticas totais (sigma_{ij}*n_j, incluindo
!                    a parcela de poropressao -alpha_eff * p * n_i)
!         q_n      : fluxo normal externo de fluido de Darcy (-kappa * dp/dn)
!
!   Equacao Integral de Contorno acoplada livre de integrais de dominio:
!         c(xi) * u(xi) + int_Gamma T*(xi,x) * u(x) dGamma
!                       = int_Gamma U*(xi,x) * t(x) dGamma
!   com c(xi) = (1/2)*I em contorno suave e c(xi) = I para pontos internos.
!   A discretizacao com elementos constantes gera o sistema real (3*NE x 3*NE):
!         H * u = G * t   ===>   A * x = f   (resolvido via LAPACK DGESV)
!
! Organizacao modular do codigo:
!   1. poro_kinds_mod  : Precisao numerica (real64) e constantes matematicas
!   2. poro_types_mod  : Tipos derivados (material poroelastico e problema)
!   3. poro_solver_mod : Equilibracao bilateral, restricao ortogonal de modos
!                        de corpo rigido / potencial livre e LAPACK DGESV
!   4. poro_bem_mod    : Solucoes fundamentais 2D (Kelvin, Laplace e nucleos
!                        poroelasticos de contorno), integracoes analitica
!                        singular e regular, montagem OpenMP e campos internos
!   5. poro_io_mod     : Leitura/eco da entrada e gravacao dos relatorios
!   6. program porostatic : Fluxo principal da analise poroelastoestatica 2D
!===============================================================================

!-------------------------------------------------------------------------------
! MODULO 1: Precisao de ponto flutuante (real64) e constantes matematicas
!-------------------------------------------------------------------------------
module poro_kinds_mod
    use, intrinsic :: iso_fortran_env, only: dp => real64, stdout => output_unit, &
                                             stderr => error_unit
    implicit none
    public

    real(dp), parameter :: PI       = acos(-1.0_dp)
    real(dp), parameter :: TWO_PI   = 2.0_dp * PI
    real(dp), parameter :: FOUR_PI  = 4.0_dp * PI
    real(dp), parameter :: EIGHT_PI = 8.0_dp * PI
end module poro_kinds_mod


!-------------------------------------------------------------------------------
! MODULO 2: Estruturas de dados da Poroelastoestatica Linear 2D
!-------------------------------------------------------------------------------
module poro_types_mod
    use poro_kinds_mod, only: dp
    implicit none
    public

    integer, parameter :: PLANE_STRAIN = 1
    integer, parameter :: PLANE_STRESS = 2

    ! Propriedades fisicas drenadas/hidraulicas e constantes efetivas 2D
    type :: poro_material_t
        ! Parametros fisicos de entrada
        real(dp) :: ge         = 0.0_dp       ! Modulo de cisalhamento drenado G (mu)
        real(dp) :: nu         = 0.0_dp       ! Coeficiente de Poisson drenado (nu)
        real(dp) :: kappa      = 0.0_dp       ! Permeabilidade hidraulica de Darcy (k / mu_f)
        real(dp) :: alpha_biot = 0.0_dp       ! Coeficiente de tensao efetiva de Biot (alpha)
        integer  :: iplane     = PLANE_STRAIN ! 1 = deformacao plana, 2 = tensao plana

        ! Constantes derivadas ajustadas conforme IPLANE em init_material_constants
        real(dp) :: e_young   = 0.0_dp ! Modulo de Young drenado E = 2*G*(1 + nu)
        real(dp) :: nu_eff    = 0.0_dp ! Coeficiente de Poisson efetivo 2D
        real(dp) :: alpha_eff = 0.0_dp ! Coeficiente de acoplamento de Biot efetivo 2D
        real(dp) :: xlame_eff = 0.0_dp ! 1a constante de Lame drenada efetiva lambda_eff
        real(dp) :: p_mod_eff = 0.0_dp ! Modulo longitudinal/edometrico efetivo lambda_eff + 2*G
        real(dp) :: eta_eff   = 0.0_dp ! Coeficiente de tensao poroelastica (Detournay & Cheng)
        real(dp) :: beta_eff  = 0.0_dp ! Fator de contorno alpha_eff/(lambda_eff + 2*G) = eta_eff/G
    end type poro_material_t

    ! Discretizacao geometrica, condicoes de contorno e pontos internos
    type :: poro_problem_t
        character(len=80) :: title = ''
        integer  :: np      = 0       ! Numero de pontos extremos no contorno
        integer  :: ne      = 0       ! Numero de elementos constantes (= nos)
        integer  :: ln      = 0       ! Numero de pontos internos de pos-calculo
        real(dp) :: l_scale = 1.0_dp  ! Escala caracteristica p/ logaritmos (evita escala degenerada)

        type(poro_material_t) :: mat

        real(dp), allocatable :: x(:), y(:)     ! Pontos extremos (np)
        integer,  allocatable :: conec(:, :)    ! Conectividade explicita (2, ne)
        real(dp), allocatable :: xm(:), ym(:)   ! Pontos medios / nos de colocacao (ne)
        real(dp), allocatable :: nx(:), ny(:)   ! Vetor normal unitario externo (ne)
        real(dp), allocatable :: elen(:)        ! Comprimento de cada elemento (ne)
        integer,  allocatable :: kode(:)        ! Codigos das CCs (3*ne): 0=primaria, 1=secundaria
        real(dp), allocatable :: bc(:)          ! Valores reais prescritos no contorno (3*ne)
        real(dp), allocatable :: cx(:), cy(:)   ! Coordenadas dos pontos internos (ln)
    end type poro_problem_t

contains

    subroutine free_problem(prob)
        type(poro_problem_t), intent(inout) :: prob

        if (allocated(prob%x))     deallocate(prob%x)
        if (allocated(prob%y))     deallocate(prob%y)
        if (allocated(prob%conec)) deallocate(prob%conec)
        if (allocated(prob%xm))    deallocate(prob%xm)
        if (allocated(prob%ym))    deallocate(prob%ym)
        if (allocated(prob%nx))    deallocate(prob%nx)
        if (allocated(prob%ny))    deallocate(prob%ny)
        if (allocated(prob%elen))  deallocate(prob%elen)
        if (allocated(prob%kode))  deallocate(prob%kode)
        if (allocated(prob%bc))    deallocate(prob%bc)
        if (allocated(prob%cx))    deallocate(prob%cx)
        if (allocated(prob%cy))    deallocate(prob%cy)
    end subroutine free_problem

end module poro_types_mod


!-------------------------------------------------------------------------------
! MODULO 3: Solucao do sistema algebrico linear real A * x = f via LAPACK DGESV
!           com equilibracao bilateral (linhas e colunas) e tratamento exato
!           de modos de corpo rigido em problemas autoequilibrados de tracao pura
!           e de estado constante de poropressao em contorno impermeavel puro
!-------------------------------------------------------------------------------
module poro_solver_mod
    use poro_kinds_mod, only: dp, stderr
    use poro_types_mod, only: poro_problem_t
    implicit none
    private
    public :: solve_real_system, solve_poroelastic_system

    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            implicit none
            integer,  intent(in)    :: n, nrhs, lda, ldb
            integer,  intent(out)   :: ipiv(n), info
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
        end subroutine dgesv
    end interface

contains

    !---------------------------------------------------------------------------
    ! 3.1 Resolve um sistema real denso M * y = g via equilibracao bilateral por
    !     normas infinito de linhas e colunas seguida de LAPACK DGESV (LU):
    !         (D_r * M * D_c) * z = D_r * g,     y = D_c * z
    !---------------------------------------------------------------------------
    subroutine solve_real_system(a_mat, rhs_sol)
        real(dp), intent(inout) :: a_mat(:, :)
        real(dp), intent(inout) :: rhs_sol(:)

        integer :: n, i, j, info
        real(dp) :: row_max, col_max
        integer,  allocatable :: ipiv(:)
        real(dp), allocatable :: row_scale(:), col_scale(:)

        n = size(rhs_sol)
        allocate(ipiv(n), row_scale(n), col_scale(n))

        ! 1. Equilibracao das linhas pela norma infinito de cada equacao
        do i = 1, n
            row_max = maxval(abs(a_mat(i, 1:n)))
            row_scale(i) = merge(1.0_dp / row_max, 1.0_dp, row_max > tiny(1.0_dp))
        end do

        do j = 1, n
            do i = 1, n
                a_mat(i, j) = a_mat(i, j) * row_scale(i)
            end do
        end do
        do i = 1, n
            rhs_sol(i) = rhs_sol(i) * row_scale(i)
        end do

        ! 2. Equilibracao das colunas pela norma infinito apos escalonamento das linhas
        do j = 1, n
            col_max = maxval(abs(a_mat(1:n, j)))
            col_scale(j) = merge(1.0_dp / col_max, 1.0_dp, col_max > tiny(1.0_dp))
            do i = 1, n
                a_mat(i, j) = a_mat(i, j) * col_scale(j)
            end do
        end do

        ! 3. Fatoracao LU real com pivoteamento parcial (LAPACK DGESV)
        call dgesv(n, 1, a_mat, size(a_mat, 1), ipiv, rhs_sol, n, info)

        if (info /= 0) then
            deallocate(ipiv, row_scale, col_scale)
            write(stderr, '(A,I0)') 'ERRO NO SOLVER LAPACK DGESV: info = ', info
            error stop 'Sistema linear singular ou argumento invalido em DGESV.'
        end if

        ! 4. Recupera y = D_c * z
        do j = 1, n
            rhs_sol(j) = rhs_sol(j) * col_scale(j)
        end do

        deallocate(ipiv, row_scale, col_scale)
    end subroutine solve_real_system

    !---------------------------------------------------------------------------
    ! 3.2 Diagonalizacao de Jacobi para matriz real simetrica 3x3 (identifica
    !     eventuais modos planos de corpo rigido nao restringidos pelas CCs)
    !---------------------------------------------------------------------------
    pure subroutine jacobi_sym_3x3(a_in, evals, evecs)
        real(dp), intent(in)  :: a_in(3, 3)
        real(dp), intent(out) :: evals(3), evecs(3, 3)

        real(dp) :: a(3, 3), c, s, tau, t, off_max, app, aqq, apq, vip, viq
        integer  :: iter, p, q, p_idx, q_idx, i

        a = a_in
        evecs = 0.0_dp
        do i = 1, 3
            evecs(i, i) = 1.0_dp
        end do

        do iter = 1, 30
            p = 1; q = 2
            off_max = abs(a(1, 2))
            do p_idx = 1, 2
                do q_idx = p_idx + 1, 3
                    if (abs(a(p_idx, q_idx)) > off_max) then
                        off_max = abs(a(p_idx, q_idx))
                        p = p_idx
                        q = q_idx
                    end if
                end do
            end do

            if (off_max <= 1.0e-15_dp * (abs(a(1, 1)) + abs(a(2, 2)) + abs(a(3, 3)))) exit

            apq = a(p, q)
            app = a(p, p)
            aqq = a(q, q)
            tau = (aqq - app) / (2.0_dp * apq)
            if (tau >= 0.0_dp) then
                t =  1.0_dp / (tau + hypot(1.0_dp, tau))
            else
                t = -1.0_dp / (-tau + hypot(1.0_dp, tau))
            end if
            c = 1.0_dp / hypot(1.0_dp, t)
            s = t * c

            a(p, p) = app - t * apq
            a(q, q) = aqq + t * apq
            a(p, q) = 0.0_dp
            a(q, p) = 0.0_dp

            do i = 1, 3
                if (i /= p .and. i /= q) then
                    vip     = a(i, p)
                    viq     = a(i, q)
                    a(i, p) = c * vip - s * viq
                    a(p, i) = a(i, p)
                    a(i, q) = s * vip + c * viq
                    a(q, i) = a(i, q)
                end if
            end do

            do i = 1, 3
                vip         = evecs(i, p)
                viq         = evecs(i, q)
                evecs(i, p) = c * vip - s * viq
                evecs(i, q) = s * vip + c * viq
            end do
        end do

        evals(1) = a(1, 1)
        evals(2) = a(2, 2)
        evals(3) = a(3, 3)
    end subroutine jacobi_sym_3x3

    !---------------------------------------------------------------------------
    ! 3.3 Resolve o sistema global do MEC Poroelastoestatico:
    !     - Quando as CCs de deslocamento bloqueiam os 3 modos planos de corpo
    !       rigido (e ha ao menos um contorno com poropressao prescrita), resolve
    !       diretamente A * x = f via DGESV equilibrado.
    !     - Quando o problema possui tracao prescrita em todo o contorno (ex.:
    !       cilindro/poco vazado livre de tracoes sob gradiente radial de
    !       poropressao) ou apoios parciais com rotacao/translacao livre, impoe
    !       exatamente as condicoes integrais de ortogonalidade aos modos livres
    !       de corpo rigido via multiplicadores de Lagrange (sistema orlado
    !       resolvido em chamada unica ao DGESV), fixando a solucao canonica de
    !       translacao e rotacao medias nulas sem apoios pontuais artificiais.
    !---------------------------------------------------------------------------
    subroutine solve_poroelastic_system(prob, a_mat, rhs_sol)
        type(poro_problem_t), intent(in)    :: prob
        real(dp),             intent(inout) :: a_mat(:, :)
        real(dp),             intent(inout) :: rhs_sol(:)

        integer  :: ne, ndof, e, idx_x, idx_y, idx_p, m, k, n_rbm, n_p_null, n_aug
        real(dp) :: perim, xc, yc, rc, rx, ry, v_mode(2, 3), g_fix(3, 3)
        real(dp) :: evals(3), evecs(3, 3), ref_eval, coef(3), w_norm
        logical  :: all_flux_prescribed
        real(dp), allocatable :: r_cols(:, :), w_cols(:, :), aug_mat(:, :), aug_rhs(:)

        ne   = prob%ne
        ndof = 3 * ne

        ! Verifica se todas as CCs hidraulicas sao de fluxo q_n prescrito (Neumann puro)
        all_flux_prescribed = .true.
        do e = 1, ne
            if (prob%kode(3 * e) <= 0) then
                all_flux_prescribed = .false.
                exit
            end if
        end do
        n_p_null = merge(1, 0, all_flux_prescribed)

        ! Centroide do contorno ponderado pelo comprimento dos elementos e raio caracteristico
        perim = sum(prob%elen(1:ne))
        xc    = sum(prob%elen(1:ne) * prob%xm(1:ne)) / perim
        yc    = sum(prob%elen(1:ne) * prob%ym(1:ne)) / perim
        rc    = 0.0_dp
        do e = 1, ne
            rc = max(rc, hypot(prob%xm(e) - xc, prob%ym(e) - yc))
        end do
        if (rc <= tiny(1.0_dp)) rc = 1.0_dp

        ! Matriz de Gram 3x3 das restricoes cinematicas de deslocamento prescrito (KODE == 0)
        ! sobre os 3 modos planos de corpo rigido: (1,0), (0,1), (-(y-yc)/rc, +(x-xc)/rc)
        g_fix = 0.0_dp
        do e = 1, ne
            rx = (prob%xm(e) - xc) / rc
            ry = (prob%ym(e) - yc) / rc
            v_mode(1, 1) =  1.0_dp; v_mode(2, 1) = 0.0_dp
            v_mode(1, 2) =  0.0_dp; v_mode(2, 2) = 1.0_dp
            v_mode(1, 3) = -ry;     v_mode(2, 3) = rx

            idx_x = 3 * e - 2
            idx_y = 3 * e - 1
            if (prob%kode(idx_x) <= 0) then
                do m = 1, 3
                    do k = 1, 3
                        g_fix(m, k) = g_fix(m, k) + prob%elen(e) * v_mode(1, m) * v_mode(1, k)
                    end do
                end do
            end if
            if (prob%kode(idx_y) <= 0) then
                do m = 1, 3
                    do k = 1, 3
                        g_fix(m, k) = g_fix(m, k) + prob%elen(e) * v_mode(2, m) * v_mode(2, k)
                    end do
                end do
            end if
        end do

        call jacobi_sym_3x3(g_fix, evals, evecs)
        ref_eval = max(maxval(evals), perim)
        n_rbm = count(evals <= 1.0e-10_dp * ref_eval)

        ! Caso padrao bem vinculado: resolve diretamente via DGESV equilibrado
        if (n_rbm == 0 .and. n_p_null == 0) then
            call solve_real_system(a_mat, rhs_sol)
            return
        end if

        ! Monta os vetores de ortogonalidade (R) e estabilizacao adjunta de Fredholm (W)
        n_aug = n_rbm + n_p_null
        allocate(r_cols(ndof, n_aug), w_cols(ndof, n_aug))
        r_cols = 0.0_dp
        w_cols = 0.0_dp

        k = 0
        do m = 1, 3
            if (evals(m) <= 1.0e-10_dp * ref_eval) then
                k    = k + 1
                coef = evecs(1:3, m)
                do e = 1, ne
                    rx = (prob%xm(e) - xc) / rc
                    ry = (prob%ym(e) - yc) / rc
                    idx_x = 3 * e - 2
                    idx_y = 3 * e - 1

                    w_cols(idx_x, k) = coef(1) - coef(3) * ry
                    w_cols(idx_y, k) = coef(2) + coef(3) * rx

                    if (prob%kode(idx_x) > 0) then
                        r_cols(idx_x, k) = (prob%elen(e) / perim) * w_cols(idx_x, k)
                    end if
                    if (prob%kode(idx_y) > 0) then
                        r_cols(idx_y, k) = (prob%elen(e) / perim) * w_cols(idx_y, k)
                    end if
                end do

                w_norm = norm2(w_cols(1:ndof, k))
                if (w_norm > tiny(1.0_dp)) w_cols(1:ndof, k) = w_cols(1:ndof, k) / w_norm
            end if
        end do

        if (n_p_null == 1) then
            k = n_aug
            do e = 1, ne
                idx_p            = 3 * e
                w_cols(idx_p, k) = 1.0_dp
                r_cols(idx_p, k) = prob%elen(e) / perim
            end do
            w_norm = norm2(w_cols(1:ndof, k))
            if (w_norm > tiny(1.0_dp)) w_cols(1:ndof, k) = w_cols(1:ndof, k) / w_norm
        end if

        allocate(aug_mat(ndof + n_aug, ndof + n_aug), aug_rhs(ndof + n_aug))
        aug_mat = 0.0_dp
        aug_rhs = 0.0_dp

        aug_mat(1:ndof, 1:ndof)               = a_mat(1:ndof, 1:ndof)
        aug_mat(1:ndof, ndof + 1:ndof + n_aug) = w_cols(1:ndof, 1:n_aug)
        aug_mat(ndof + 1:ndof + n_aug, 1:ndof) = transpose(r_cols(1:ndof, 1:n_aug))
        aug_rhs(1:ndof)                        = rhs_sol(1:ndof)

        call solve_real_system(aug_mat, aug_rhs)
        rhs_sol(1:ndof) = aug_rhs(1:ndof)

        deallocate(r_cols, w_cols, aug_mat, aug_rhs)
    end subroutine solve_poroelastic_system

end module poro_solver_mod


!-------------------------------------------------------------------------------
! MODULO 4: Formulacao do MEC para Poroelastoestatica Linear 2D de Biot
!           (Elementos Constantes, Estado Plano de Deformacao ou de Tensao,
!            Transformacao Exata ao Contorno sem Integrais de Dominio)
!-------------------------------------------------------------------------------
module poro_bem_mod
    use poro_kinds_mod, only: dp, PI, TWO_PI, FOUR_PI, EIGHT_PI
    use poro_types_mod, only: poro_material_t, poro_problem_t, &
                              PLANE_STRAIN, PLANE_STRESS
    implicit none
    private
    public :: init_material_constants, compute_boundary_geometry, &
              fundamental_kernels_2d, internal_gradient_kernels_2d, &
              integrate_off_diagonal_element, integrate_singular_element, &
              assemble_gh_matrices, apply_boundary_conditions, &
              recover_boundary_and_internal

    ! Quadratura de Gauss-Legendre de 8 pontos no intervalo padrao [-1, +1]
    real(dp), parameter :: GAUSS_XI(8) = [ &
        -0.96028985649753623168_dp, -0.79666647741362673959_dp, &
        -0.52553240991632898582_dp, -0.18343464249564980494_dp, &
         0.18343464249564980494_dp,  0.52553240991632898582_dp, &
         0.79666647741362673959_dp,  0.96028985649753623168_dp  &
    ]

    real(dp), parameter :: GAUSS_W(8) = [ &
         0.10122853629037625915_dp,  0.22238103445337447054_dp, &
         0.31370664587788728734_dp,  0.36268378337836198297_dp, &
         0.36268378337836198297_dp,  0.31370664587788728734_dp, &
         0.22238103445337447054_dp,  0.10122853629037625915_dp  &
    ]

contains

    !---------------------------------------------------------------------------
    ! 4.1 Inicializa as constantes constitutivas efetivas para Estado Plano de
    !     Deformacao (IPLANE = 1) ou Estado Plano de Tensao (IPLANE = 2)
    !---------------------------------------------------------------------------
    subroutine init_material_constants(mat)
        type(poro_material_t), intent(inout) :: mat

        if (mat%ge <= 0.0_dp) then
            error stop 'ERRO: Modulo de cisalhamento drenado invalido (requer G > 0).'
        end if
        if (mat%kappa <= 0.0_dp) then
            error stop 'ERRO: Permeabilidade hidraulica de Darcy invalida (requer kappa > 0).'
        end if

        select case (mat%iplane)
        case (PLANE_STRAIN)
            if (mat%nu <= -1.0_dp .or. mat%nu >= 0.5_dp) then
                error stop 'ERRO: Em estado plano de deformacao requer-se -1 < nu < 0.5.'
            end if
            mat%nu_eff    = mat%nu
            mat%alpha_eff = mat%alpha_biot
        case (PLANE_STRESS)
            if (mat%nu <= -1.0_dp .or. mat%nu > 0.5_dp) then
                error stop 'ERRO: Em estado plano de tensao requer-se -1 < nu <= 0.5.'
            end if
            mat%nu_eff    = mat%nu / (1.0_dp + mat%nu)
            mat%alpha_eff = ((1.0_dp - 2.0_dp * mat%nu) / (1.0_dp - mat%nu)) * mat%alpha_biot
        case default
            error stop 'ERRO: Flag IPLANE invalida (use 1 = deformacao plana ou 2 = tensao plana).'
        end select

        mat%e_young   = 2.0_dp * mat%ge * (1.0_dp + mat%nu)
        mat%xlame_eff = 2.0_dp * mat%ge * mat%nu_eff / (1.0_dp - 2.0_dp * mat%nu_eff)
        mat%p_mod_eff = mat%xlame_eff + 2.0_dp * mat%ge
        mat%beta_eff  = mat%alpha_eff / mat%p_mod_eff
        mat%eta_eff   = mat%ge * mat%beta_eff
    end subroutine init_material_constants

    !---------------------------------------------------------------------------
    ! 4.2 Geometria local de um elemento retilineo constante (n1 -> n2)
    !     Convencao: contorno externo em sentido anti-horario e cavidades/furos
    !     internos em sentido horario => normal externa unitaria:
    !         normal = [ +(y2 - y1)/L , -(x2 - x1)/L ]
    !---------------------------------------------------------------------------
    pure subroutine element_geometry(x1, y1, x2, y2, xm, ym, half_len, tangent, normal)
        real(dp), intent(in)  :: x1, y1, x2, y2
        real(dp), intent(out) :: xm, ym, half_len, tangent(2), normal(2)

        real(dp) :: ax, ay

        ax       = 0.5_dp * (x2 - x1)
        ay       = 0.5_dp * (y2 - y1)
        xm       = 0.5_dp * (x1 + x2)
        ym       = 0.5_dp * (y1 + y2)
        half_len = hypot(ax, ay)

        tangent(1) = ax / half_len
        tangent(2) = ay / half_len
        normal(1)  =  tangent(2)
        normal(2)  = -tangent(1)
    end subroutine element_geometry

    subroutine compute_boundary_geometry(prob)
        type(poro_problem_t), intent(inout) :: prob

        integer  :: e, n1, n2
        real(dp) :: half_len, tang(2), norm_v(2), span_x, span_y, diam

        !$omp parallel do default(none) shared(prob) private(e, n1, n2, half_len, tang, norm_v)
        do e = 1, prob%ne
            n1 = prob%conec(1, e)
            n2 = prob%conec(2, e)
            call element_geometry( &
                prob%x(n1), prob%y(n1), prob%x(n2), prob%y(n2), &
                prob%xm(e), prob%ym(e), half_len, tang, norm_v &
            )
            prob%nx(e)   = norm_v(1)
            prob%ny(e)   = norm_v(2)
            prob%elen(e) = 2.0_dp * half_len
        end do
        !$omp end parallel do

        ! Escala caracteristica L_scale = 4 * D_max garante r / L_scale < 1 em todo
        ! o contorno, eliminando escalas logaritmicas degeneradas (Yan & Sloan, 1988)
        span_x = maxval(prob%x(1:prob%np)) - minval(prob%x(1:prob%np))
        span_y = maxval(prob%y(1:prob%np)) - minval(prob%y(1:prob%np))
        diam   = hypot(span_x, span_y)
        prob%l_scale = merge(4.0_dp * diam, 1.0_dp, diam > tiny(1.0_dp))
    end subroutine compute_boundary_geometry

    !---------------------------------------------------------------------------
    ! 4.3 Nucleos integrais de contorno 2D em ordem matricial direta (row, col):
    !       c(xi)*u(xi) + int_Gamma t_ker * u dGamma = int_Gamma u_ker * t dGamma
    !     onde xi = (xp, yp) e o ponto fonte/colocacao e x = (xco, yco) e o ponto
    !     campo no contorno com normal externa 'normal':
    !       - Bloco (1:2, 1:2): Solucao fundamental elastoestatica 2D de Kelvin
    !       - Bloco (1:2, 3)  : Nucleos poroelasticos U*_{i3} e T*_{i3} (Biot / Rizzo-Shippy)
    !       - Bloco (3,   1:2): Nulo (fluxo estacionario de Darcy desacoplado de u)
    !       - Bloco (3,   3)  : Solucao fundamental hidraulica 2D de Laplace / Darcy
    !---------------------------------------------------------------------------
    pure subroutine fundamental_kernels_2d(xp, yp, xco, yco, normal, mat, l_scale, u_ker, t_ker)
        real(dp),              intent(in)  :: xp, yp, xco, yco, normal(2), l_scale
        type(poro_material_t), intent(in)  :: mat
        real(dp),              intent(out) :: u_ker(3, 3), t_ker(3, 3)

        real(dp) :: rx(2), r_dist, rd(2), drdn, ln_l_over_r, ln_rs
        real(dp) :: c_u, c_t, c_pe_t, c_pe_u, one_m_2nu, three_m_4nu, dij
        integer  :: i, j

        rx(1)  = xco - xp
        rx(2)  = yco - yp
        r_dist = hypot(rx(1), rx(2))
        rd(1)  = rx(1) / r_dist
        rd(2)  = rx(2) / r_dist
        drdn   = rd(1) * normal(1) + rd(2) * normal(2)

        ln_l_over_r = log(l_scale / r_dist)
        ln_rs       = -ln_l_over_r - 0.5_dp   ! ln(r / L_scale) - 1/2

        one_m_2nu   = 1.0_dp - 2.0_dp * mat%nu_eff
        three_m_4nu = 3.0_dp - 4.0_dp * mat%nu_eff

        c_u    =  1.0_dp / (EIGHT_PI * mat%ge * (1.0_dp - mat%nu_eff))
        c_t    = -1.0_dp / (FOUR_PI * (1.0_dp - mat%nu_eff) * r_dist)
        c_pe_t =  mat%beta_eff / FOUR_PI
        c_pe_u = -mat%beta_eff / (FOUR_PI * mat%kappa)

        u_ker = 0.0_dp
        t_ker = 0.0_dp

        ! 1. Nucleos elastoestaticos 2D de Kelvin U*_{ij} e T*_{ij} (i, j = 1, 2)
        do j = 1, 2
            do i = 1, 2
                dij = merge(1.0_dp, 0.0_dp, i == j)
                u_ker(i, j) = c_u * (three_m_4nu * ln_l_over_r * dij + rd(i) * rd(j))
                t_ker(i, j) = c_t * (drdn * (one_m_2nu * dij + 2.0_dp * rd(i) * rd(j)) &
                            + one_m_2nu * (normal(i) * rd(j) - normal(j) * rd(i)))
            end do
        end do

        ! 2. Nucleos poroelasticos 2D de contorno (analogia de Biot / Rizzo & Shippy, col = 3)
        do i = 1, 2
            u_ker(i, 3) = c_pe_u * rx(i) * ln_rs
            t_ker(i, 3) = c_pe_t * (normal(i) * ln_rs + rd(i) * drdn)
        end do

        ! 3. Nucleos hidraulicos estacionarios 2D de Laplace / Darcy (row = 3, col = 3)
        !    Como q_n = -kappa * dp/dn, tem-se U*_{33} = +ln(r/L_scale)/(2*pi*kappa)
        u_ker(3, 3) = -ln_l_over_r / (TWO_PI * mat%kappa)
        t_ker(3, 3) = -drdn / (TWO_PI * r_dist)
    end subroutine fundamental_kernels_2d

    !---------------------------------------------------------------------------
    ! 4.4 Derivadas analiticas exatas dos nucleos integrais em relacao as
    !     coordenadas do ponto interno xi = (xp, yp) para avaliacao de:
    !       - Gradiente de deslocamentos du_k / d(xi_l)  (k = 1,2 ; l = 1,2)
    !       - Fluxos internos de Darcy   q_l = -kappa * dp / d(xi_l)
    !---------------------------------------------------------------------------
    pure subroutine internal_gradient_kernels_2d( &
        xp, yp, xco, yco, normal, mat, l_scale, du_ker, dt_ker, qu_ker, qt_ker &
    )
        real(dp),              intent(in)  :: xp, yp, xco, yco, normal(2), l_scale
        type(poro_material_t), intent(in)  :: mat
        real(dp),              intent(out) :: du_ker(2, 3, 2), dt_ker(2, 3, 2)
        real(dp),              intent(out) :: qu_ker(2), qt_ker(2)

        real(dp) :: rx(2), r_dist, r2, rd(2), drdn, ln_rs
        real(dp) :: c_du, c_dt, c_pe_du, c_pe_dt, one_m_2nu, three_m_4nu
        real(dp) :: dkm, dkl, dml, term_a, term_b
        integer  :: k, m, l

        rx(1)  = xco - xp
        rx(2)  = yco - yp
        r_dist = hypot(rx(1), rx(2))
        r2     = r_dist * r_dist
        rd(1)  = rx(1) / r_dist
        rd(2)  = rx(2) / r_dist
        drdn   = rd(1) * normal(1) + rd(2) * normal(2)
        ln_rs  = log(r_dist / l_scale) - 0.5_dp

        one_m_2nu   = 1.0_dp - 2.0_dp * mat%nu_eff
        three_m_4nu = 3.0_dp - 4.0_dp * mat%nu_eff

        c_du    =  1.0_dp / (EIGHT_PI * mat%ge * (1.0_dp - mat%nu_eff) * r_dist)
        c_dt    = -1.0_dp / (FOUR_PI * (1.0_dp - mat%nu_eff) * r2)
        c_pe_du =  mat%beta_eff / (FOUR_PI * mat%kappa)
        c_pe_dt =  mat%beta_eff / (FOUR_PI * r_dist)

        do l = 1, 2
            do m = 1, 2
                do k = 1, 2
                    dkm = merge(1.0_dp, 0.0_dp, k == m)
                    dkl = merge(1.0_dp, 0.0_dp, k == l)
                    dml = merge(1.0_dp, 0.0_dp, m == l)

                    du_ker(k, m, l) = c_du * ( &
                        three_m_4nu * dkm * rd(l) - dkl * rd(m) - dml * rd(k) &
                        + 2.0_dp * rd(k) * rd(m) * rd(l) &
                    )

                    term_a = -normal(l) * dkm - normal(k) * dml + normal(m) * dkl &
                           + 2.0_dp * rd(l) * (drdn * dkm + normal(k) * rd(m) - normal(m) * rd(k))
                    term_b = -normal(l) * rd(k) * rd(m) &
                           - drdn * (dkl * rd(m) + dml * rd(k)) &
                           + 4.0_dp * drdn * rd(k) * rd(m) * rd(l)

                    dt_ker(k, m, l) = c_dt * (one_m_2nu * term_a + 2.0_dp * term_b)
                end do
            end do

            do k = 1, 2
                dkl = merge(1.0_dp, 0.0_dp, k == l)
                du_ker(k, 3, l) = c_pe_du * (dkl * ln_rs + rd(k) * rd(l))
                dt_ker(k, 3, l) = c_pe_dt * ( &
                    drdn * (2.0_dp * rd(k) * rd(l) - dkl) &
                    - normal(k) * rd(l) - rd(k) * normal(l) &
                )
            end do

            ! Nucleos de fluxo interno de Darcy q_l(xi) = int [qu_ker(l)*q_n - qt_ker(l)*p] dGamma
            qu_ker(l) = rd(l) / (TWO_PI * r_dist)
            qt_ker(l) = mat%kappa * (2.0_dp * rd(l) * drdn - normal(l)) / (TWO_PI * r2)
        end do
    end subroutine internal_gradient_kernels_2d

    !---------------------------------------------------------------------------
    ! 4.5 Integracao regular (fora da diagonal, i /= j, ou ponto interno) via
    !     quadratura de Gauss-Legendre de 8 pontos com subdivisao automatica
    !     em sub-segmentos quando o ponto fonte esta proximo ao elemento
    !---------------------------------------------------------------------------
    pure subroutine integrate_off_diagonal_element( &
        xp, yp, x1, y1, x2, y2, mat, l_scale, g_sub, h_sub &
    )
        real(dp),              intent(in)  :: xp, yp, x1, y1, x2, y2, l_scale
        type(poro_material_t), intent(in)  :: mat
        real(dp),              intent(out) :: g_sub(3, 3), h_sub(3, 3)

        real(dp) :: xm, ym, half_len, tang(2), normal(2), dist_mid, elem_len
        real(dp) :: sx1, sy1, sx2, sy2, smx, smy, shx, shy, sh_len
        real(dp) :: x_gauss, y_gauss, jac_weight, u_ker(3, 3), t_ker(3, 3)
        integer  :: n_sub, isub, ig

        call element_geometry(x1, y1, x2, y2, xm, ym, half_len, tang, normal)
        elem_len = 2.0_dp * half_len
        dist_mid = hypot(xm - xp, ym - yp)

        if (dist_mid < 0.75_dp * elem_len) then
            n_sub = 8
        else if (dist_mid < 2.5_dp * elem_len) then
            n_sub = 4
        else
            n_sub = 1
        end if

        g_sub  = 0.0_dp
        h_sub  = 0.0_dp
        sh_len = half_len / real(n_sub, kind=dp)

        do isub = 1, n_sub
            sx1 = x1 + (x2 - x1) * real(isub - 1, kind=dp) / real(n_sub, kind=dp)
            sy1 = y1 + (y2 - y1) * real(isub - 1, kind=dp) / real(n_sub, kind=dp)
            sx2 = x1 + (x2 - x1) * real(isub,     kind=dp) / real(n_sub, kind=dp)
            sy2 = y1 + (y2 - y1) * real(isub,     kind=dp) / real(n_sub, kind=dp)
            smx = 0.5_dp * (sx1 + sx2)
            smy = 0.5_dp * (sy1 + sy2)
            shx = 0.5_dp * (sx2 - sx1)
            shy = 0.5_dp * (sy2 - sy1)

            do ig = 1, 8
                x_gauss    = smx + shx * GAUSS_XI(ig)
                y_gauss    = smy + shy * GAUSS_XI(ig)
                jac_weight = GAUSS_W(ig) * sh_len

                call fundamental_kernels_2d( &
                    xp, yp, x_gauss, y_gauss, normal, mat, l_scale, u_ker, t_ker &
                )

                g_sub = g_sub + u_ker * jac_weight
                h_sub = h_sub + t_ker * jac_weight
            end do
        end do
    end subroutine integrate_off_diagonal_element

    !---------------------------------------------------------------------------
    ! 4.6 Integracao analitica exata sobre o elemento singular (diagonal, i == j)
    !     Sobre um elemento retilineo constante com colocacao no ponto medio:
    !       - dr/dn = 0 identicamente e PV int_{-a}^{+a} (1/tau) dtau = 0;
    !       - Termos livres c_ij = (1/2)*delta_ij somados na diagonal de h_sub;
    !       - int_{-a}^{+a} ln(L_scale/|tau|) dtau = 2*a*[ln(L_scale/a) + 1];
    !       - int_{-a}^{+a} tau * [ln(|tau|/L_scale) - 1/2] dtau = 0 (impar);
    !       - int_{-a}^{+a} [ln(|tau|/L_scale) - 1/2] dtau = 2*a*[ln(a/L_scale) - 3/2].
    !---------------------------------------------------------------------------
    pure subroutine integrate_singular_element(x1, y1, x2, y2, mat, l_scale, g_sub, h_sub)
        real(dp),              intent(in)  :: x1, y1, x2, y2, l_scale
        type(poro_material_t), intent(in)  :: mat
        real(dp),              intent(out) :: g_sub(3, 3), h_sub(3, 3)

        real(dp) :: xm, ym, a_half, tang(2), normal(2), ln_a_over_l, pref_kelvin, dij
        integer  :: i, j

        call element_geometry(x1, y1, x2, y2, xm, ym, a_half, tang, normal)

        g_sub = 0.0_dp
        h_sub = 0.0_dp

        ln_a_over_l = log(a_half / l_scale)
        pref_kelvin = a_half / (FOUR_PI * mat%ge * (1.0_dp - mat%nu_eff))

        ! 1. Bloco mecanico de Kelvin G_{ij}^{ii} e termos livres H_{ij}^{ii} = (1/2)*delta_{ij}
        do j = 1, 2
            do i = 1, 2
                dij = merge(1.0_dp, 0.0_dp, i == j)
                g_sub(i, j) = pref_kelvin * ( &
                    (3.0_dp - 4.0_dp * mat%nu_eff) * (1.0_dp - ln_a_over_l) * dij &
                    + tang(i) * tang(j) &
                )
            end do
            h_sub(j, j) = 0.5_dp
        end do

        ! 2. Bloco poroelastico singular de contorno: G_{i3}^{ii} = 0 e H_{i3}^{ii} analitico
        do i = 1, 2
            g_sub(i, 3) = 0.0_dp
            h_sub(i, 3) = (mat%beta_eff * a_half / TWO_PI) * normal(i) * (ln_a_over_l - 1.5_dp)
        end do

        ! 3. Bloco hidraulico singular de Laplace/Darcy: G_{33}^{ii} analitico e H_{33}^{ii} = 1/2
        g_sub(3, 3) = (a_half / (PI * mat%kappa)) * (ln_a_over_l - 1.0_dp)
        h_sub(3, 3) = 0.5_dp
    end subroutine integrate_singular_element

    !---------------------------------------------------------------------------
    ! 4.7 Montagem paralela (OpenMP) das matrizes globais reais G e H (3*NE x 3*NE)
    !---------------------------------------------------------------------------
    subroutine assemble_gh_matrices(prob, g_mat, h_mat)
        type(poro_problem_t), intent(in)  :: prob
        real(dp),             intent(out) :: g_mat(:, :), h_mat(:, :)

        integer  :: i_colloc, j_elem, n1, n2
        real(dp) :: g_sub(3, 3), h_sub(3, 3)

        !$omp parallel do collapse(2) default(none) &
        !$omp shared(prob, g_mat, h_mat) &
        !$omp private(i_colloc, j_elem, n1, n2, g_sub, h_sub) schedule(static)
        do j_elem = 1, prob%ne
            do i_colloc = 1, prob%ne
                n1 = prob%conec(1, j_elem)
                n2 = prob%conec(2, j_elem)

                if (i_colloc /= j_elem) then
                    call integrate_off_diagonal_element( &
                        prob%xm(i_colloc), prob%ym(i_colloc), &
                        prob%x(n1), prob%y(n1), prob%x(n2), prob%y(n2), &
                        prob%mat, prob%l_scale, g_sub, h_sub &
                    )
                else
                    call integrate_singular_element( &
                        prob%x(n1), prob%y(n1), prob%x(n2), prob%y(n2), &
                        prob%mat, prob%l_scale, g_sub, h_sub &
                    )
                end if

                g_mat(3*i_colloc - 2 : 3*i_colloc, 3*j_elem - 2 : 3*j_elem) = g_sub
                h_mat(3*i_colloc - 2 : 3*i_colloc, 3*j_elem - 2 : 3*j_elem) = h_sub
            end do
        end do
        !$omp end parallel do
    end subroutine assemble_gh_matrices

    !---------------------------------------------------------------------------
    ! 4.8 Aplicacao das condicoes de contorno para montar A * x = f:
    !     - KODE(col) == 0: primaria (u_1, u_2 ou p) prescrita => incognita
    !       passa a ser a secundaria escalonada (t_1/G, t_2/G ou q_n/kappa).
    !     - KODE(col) == 1: secundaria (t_1, t_2 ou q_n) prescrita => incognita
    !       permanece sendo a primaria em H.
    !---------------------------------------------------------------------------
    subroutine apply_boundary_conditions(prob, g_mat, h_mat, rhs_vec)
        type(poro_problem_t), intent(in)    :: prob
        real(dp),             intent(inout) :: g_mat(:, :), h_mat(:, :)
        real(dp),             intent(out)   :: rhs_vec(:)

        integer  :: ne, ndof, elem, dof, col, row
        real(dp) :: scale_sec, swap_tmp, row_sum

        ne   = prob%ne
        ndof = 3 * ne

        !$omp parallel do default(none) shared(prob, g_mat, h_mat, ne, ndof) &
        !$omp private(elem, dof, col, row, scale_sec, swap_tmp)
        do elem = 1, ne
            do dof = 1, 3
                col = 3 * (elem - 1) + dof
                if (prob%kode(col) <= 0) then
                    scale_sec = merge(prob%mat%ge, prob%mat%kappa, dof < 3)
                    do row = 1, ndof
                        swap_tmp        = g_mat(row, col) * scale_sec
                        g_mat(row, col) = -h_mat(row, col)
                        h_mat(row, col) = -swap_tmp
                    end do
                end if
            end do
        end do
        !$omp end parallel do

        !$omp parallel do default(none) shared(prob, g_mat, rhs_vec, ndof) &
        !$omp private(row, col, row_sum)
        do row = 1, ndof
            row_sum = 0.0_dp
            do col = 1, ndof
                row_sum = row_sum + g_mat(row, col) * prob%bc(col)
            end do
            rhs_vec(row) = row_sum
        end do
        !$omp end parallel do
    end subroutine apply_boundary_conditions

    !---------------------------------------------------------------------------
    ! 4.9 Integra sobre um elemento j_elem todas as contribuicoes para um ponto
    !     interno xi = (xp, yp): campos primarios, fluxos de Darcy e gradientes
    !---------------------------------------------------------------------------
    pure subroutine accumulate_internal_element( &
        xp, yp, x1, y1, x2, y2, mat, l_scale, u_el, t_el, u_pt, q_pt, grad_u &
    )
        real(dp),              intent(in)    :: xp, yp, x1, y1, x2, y2, l_scale
        type(poro_material_t), intent(in)    :: mat
        real(dp),              intent(in)    :: u_el(3), t_el(3)
        real(dp),              intent(inout) :: u_pt(3), q_pt(2), grad_u(2, 2)

        real(dp) :: xm, ym, half_len, tang(2), normal(2), dist_mid, elem_len
        real(dp) :: sx1, sy1, sx2, sy2, smx, smy, shx, shy, sh_len
        real(dp) :: x_gauss, y_gauss, w_jac, u_ker(3, 3), t_ker(3, 3)
        real(dp) :: du_ker(2, 3, 2), dt_ker(2, 3, 2), qu_ker(2), qt_ker(2)
        integer  :: n_sub, isub, ig, r, m, l

        call element_geometry(x1, y1, x2, y2, xm, ym, half_len, tang, normal)
        elem_len = 2.0_dp * half_len
        dist_mid = hypot(xm - xp, ym - yp)

        if (dist_mid < 0.75_dp * elem_len) then
            n_sub = 12
        else if (dist_mid < 2.5_dp * elem_len) then
            n_sub = 6
        else
            n_sub = 2
        end if

        sh_len = half_len / real(n_sub, kind=dp)

        do isub = 1, n_sub
            sx1 = x1 + (x2 - x1) * real(isub - 1, kind=dp) / real(n_sub, kind=dp)
            sy1 = y1 + (y2 - y1) * real(isub - 1, kind=dp) / real(n_sub, kind=dp)
            sx2 = x1 + (x2 - x1) * real(isub,     kind=dp) / real(n_sub, kind=dp)
            sy2 = y1 + (y2 - y1) * real(isub,     kind=dp) / real(n_sub, kind=dp)
            smx = 0.5_dp * (sx1 + sx2)
            smy = 0.5_dp * (sy1 + sy2)
            shx = 0.5_dp * (sx2 - sx1)
            shy = 0.5_dp * (sy2 - sy1)

            do ig = 1, 8
                x_gauss = smx + shx * GAUSS_XI(ig)
                y_gauss = smy + shy * GAUSS_XI(ig)
                w_jac   = GAUSS_W(ig) * sh_len

                call fundamental_kernels_2d( &
                    xp, yp, x_gauss, y_gauss, normal, mat, l_scale, u_ker, t_ker &
                )
                call internal_gradient_kernels_2d( &
                    xp, yp, x_gauss, y_gauss, normal, mat, l_scale, &
                    du_ker, dt_ker, qu_ker, qt_ker &
                )

                do m = 1, 3
                    do r = 1, 3
                        u_pt(r) = u_pt(r) + w_jac * (u_ker(r, m) * t_el(m) - t_ker(r, m) * u_el(m))
                    end do
                end do

                do l = 1, 2
                    q_pt(l) = q_pt(l) + w_jac * (qu_ker(l) * t_el(3) - qt_ker(l) * u_el(3))
                    do m = 1, 3
                        do r = 1, 2
                            grad_u(r, l) = grad_u(r, l) &
                                + w_jac * (du_ker(r, m, l) * t_el(m) - dt_ker(r, m, l) * u_el(m))
                        end do
                    end do
                end do
            end do
        end do
    end subroutine accumulate_internal_element

    !---------------------------------------------------------------------------
    ! 4.10 Reconstrucao das variaveis de contorno [u_1, u_2, p], [t_1, t_2, q_n]
    !      e avaliacao pela Identidade Integral nos pontos internos (LN > 0) de:
    !        - u_intern(1:3, k)   = [ u_1, u_2, p ]
    !        - q_intern(1:2, k)   = [ q_1, q_2 ]
    !        - sig_intern(1:3, k) = [ sigma_11, sigma_22, sigma_12 ]
    !---------------------------------------------------------------------------
    subroutine recover_boundary_and_internal( &
        prob, sol_vec, u_bound, t_bound, u_intern, q_intern, sig_intern &
    )
        type(poro_problem_t), intent(in)  :: prob
        real(dp),             intent(in)  :: sol_vec(:)
        real(dp),             intent(out) :: u_bound(:), t_bound(:)
        real(dp),             intent(out) :: u_intern(:, :), q_intern(:, :), sig_intern(:, :)

        integer  :: ne, ln, elem, dof, idx, k_pt, j_elem, n1, n2
        real(dp) :: scale_sec, val_calc, u_el(3), t_el(3)
        real(dp) :: u_pt(3), q_pt(2), grad_u(2, 2), eps11, eps22, gam12, dila

        ne = prob%ne
        ln = prob%ln

        !$omp parallel do default(none) shared(prob, sol_vec, u_bound, t_bound, ne) &
        !$omp private(elem, dof, idx, scale_sec, val_calc)
        do elem = 1, ne
            do dof = 1, 3
                idx      = 3 * (elem - 1) + dof
                val_calc = sol_vec(idx)
                if (prob%kode(idx) <= 0) then
                    scale_sec    = merge(prob%mat%ge, prob%mat%kappa, dof < 3)
                    u_bound(idx) = prob%bc(idx)
                    t_bound(idx) = val_calc * scale_sec
                else
                    u_bound(idx) = val_calc
                    t_bound(idx) = prob%bc(idx)
                end if
            end do
        end do
        !$omp end parallel do

        if (ln <= 0) return

        !$omp parallel do default(none) &
        !$omp shared(prob, u_bound, t_bound, u_intern, q_intern, sig_intern, ne, ln) &
        !$omp private(k_pt, j_elem, n1, n2, u_el, t_el, u_pt, q_pt, grad_u, eps11, eps22, gam12, dila) &
        !$omp schedule(dynamic)
        do k_pt = 1, ln
            u_pt   = 0.0_dp
            q_pt   = 0.0_dp
            grad_u = 0.0_dp

            do j_elem = 1, ne
                n1   = prob%conec(1, j_elem)
                n2   = prob%conec(2, j_elem)
                u_el = u_bound(3*j_elem - 2 : 3*j_elem)
                t_el = t_bound(3*j_elem - 2 : 3*j_elem)

                call accumulate_internal_element( &
                    prob%cx(k_pt), prob%cy(k_pt), &
                    prob%x(n1), prob%y(n1), prob%x(n2), prob%y(n2), &
                    prob%mat, prob%l_scale, u_el, t_el, u_pt, q_pt, grad_u &
                )
            end do

            eps11 = grad_u(1, 1)
            eps22 = grad_u(2, 2)
            gam12 = grad_u(1, 2) + grad_u(2, 1)
            dila  = eps11 + eps22

            u_intern(1:3, k_pt) = u_pt(1:3)
            q_intern(1:2, k_pt) = q_pt(1:2)

            ! Lei constitutiva de Biot 2D para tensoes poroelasticas totais
            sig_intern(1, k_pt) = prob%mat%xlame_eff * dila + 2.0_dp * prob%mat%ge * eps11 &
                                - prob%mat%alpha_eff * u_pt(3)
            sig_intern(2, k_pt) = prob%mat%xlame_eff * dila + 2.0_dp * prob%mat%ge * eps22 &
                                - prob%mat%alpha_eff * u_pt(3)
            sig_intern(3, k_pt) = prob%mat%ge * gam12
        end do
        !$omp end parallel do
    end subroutine recover_boundary_and_internal

end module poro_bem_mod


!-------------------------------------------------------------------------------
! MODULO 5: Rotinas de Entrada e Saida de Dados (I/O)
!-------------------------------------------------------------------------------
module poro_io_mod
    use poro_kinds_mod, only: dp, stderr
    use poro_types_mod, only: poro_problem_t, PLANE_STRAIN
    implicit none
    private
    public :: read_and_echo_input, echo_derived_constants, &
              write_full_report, write_tabular_results

contains

    subroutine read_and_echo_input(inp, ipr, prob)
        integer,              intent(in)  :: inp, ipr
        type(poro_problem_t), intent(out) :: prob

        integer           :: i
        character(len=24) :: plane_str

        write(ipr, '(A)') repeat('=', 80)
        read(inp, '(A)') prob%title
        write(ipr, '(A)') trim(prob%title)
        write(ipr, '(A)') repeat('=', 80)

        read(inp, *) prob%np, prob%ne, prob%ln, prob%mat%iplane
        read(inp, *) prob%mat%ge, prob%mat%nu, prob%mat%kappa, prob%mat%alpha_biot

        if (prob%np < 3 .or. prob%ne < 3 .or. prob%ln < 0) then
            error stop 'ERRO: Dimensoes invalidas na entrada (requer NP >= 3, NE >= 3, LN >= 0).'
        end if

        plane_str = merge('PLANE STRAIN (IPLANE=1) ', 'PLANE STRESS (IPLANE=2) ', &
                          prob%mat%iplane == PLANE_STRAIN)

        write(ipr, 300) trim(plane_str), prob%np, prob%ne, prob%ln, &
                        prob%mat%ge, prob%mat%nu, prob%mat%kappa, prob%mat%alpha_biot
300     format(/' INPUT DATA (2D LINEAR POROELASTOSTATICS - ', A, ')' // &
               2X, 'NUMBER OF EXTREME BOUNDARY POINTS (NP) =', I6 / &
               2X, 'NUMBER OF CONSTANT ELEMENTS       (NE) =', I6 / &
               2X, 'NUMBER OF INTERNAL POINTS         (LN) =', I6 / &
               2X, 'DRAINED SHEAR MODULUS G (mu)           =', ES15.7 / &
               2X, 'DRAINED POISSON RATIO nu               =', ES15.7 / &
               2X, 'DARCY HYDRAULIC PERMEABILITY kappa     =', ES15.7 / &
               2X, 'BIOT EFFECTIVE STRESS COEFF alpha_biot =', ES15.7 /)

        allocate(prob%x(prob%np),  prob%y(prob%np))
        allocate(prob%conec(2, prob%ne))
        allocate(prob%xm(prob%ne), prob%ym(prob%ne))
        allocate(prob%nx(prob%ne), prob%ny(prob%ne), prob%elen(prob%ne))
        allocate(prob%kode(3 * prob%ne), prob%bc(3 * prob%ne))
        allocate(prob%cx(max(1, prob%ln)), prob%cy(max(1, prob%ln)))

        write(ipr, 500)
500     format(/2X, 'COORDINATES OF THE EXTREME POINTS OF THE BOUNDARY ELEMENTS' / &
               4X, 'POINT', 12X, 'X1', 17X, 'X2')

        read(inp, *) (prob%x(i), prob%y(i), i = 1, prob%np)
        do i = 1, prob%np
            write(ipr, '(3X,I6,2(4X,ES15.7))') i, prob%x(i), prob%y(i)
        end do

        write(ipr, 750)
750     format(//2X, 'ELEMENT CONNECTIVITY MATRIX (EXPLICIT TOPOLOGY)' / &
               4X, 'ELEM ', 6X, 'NODE 1', 6X, 'NODE 2')

        do i = 1, prob%ne
            read(inp, *) prob%conec(1, i), prob%conec(2, i)
            if (prob%conec(1, i) < 1 .or. prob%conec(1, i) > prob%np .or. &
                prob%conec(2, i) < 1 .or. prob%conec(2, i) > prob%np) then
                write(stderr, '(A,I0,A,I0,A,I0,A,I0)') &
                    'ERRO: Conectividade invalida no elemento ', i, ': (', &
                    prob%conec(1, i), ',', prob%conec(2, i), ') para NP=', prob%np
                error stop 2
            end if
            write(ipr, '(3X,I6,6X,I6,6X,I6)') i, prob%conec(1, i), prob%conec(2, i)
        end do

        write(ipr, 800)
800     format(//2X, 'MECHANICAL BOUNDARY CONDITIONS (0 = DISPLACEMENT u_i, 1 = TOTAL TRACTION t_i)' / &
               4X, 'ELEM ', 4X, 'KODE_X1', 6X, 'VALUE_X1', 7X, 'KODE_X2', 6X, 'VALUE_X2')

        do i = 1, prob%ne
            read(inp, *) prob%kode(3*i - 2), prob%bc(3*i - 2), &
                         prob%kode(3*i - 1), prob%bc(3*i - 1)
            write(ipr, '(3X,I6,6X,I2,4X,ES15.7,6X,I2,4X,ES15.7)') &
                i, prob%kode(3*i - 2), prob%bc(3*i - 2), prob%kode(3*i - 1), prob%bc(3*i - 1)
        end do

        write(ipr, 950)
950     format(//2X, 'HYDRAULIC BOUNDARY CONDITIONS (0 = PORE PRESSURE p, 1 = NORMAL DARCY FLUX q_n)' / &
               4X, 'ELEM ', 4X, 'KODE_P ', 6X, 'VALUE_P')

        do i = 1, prob%ne
            read(inp, *) prob%kode(3*i), prob%bc(3*i)
            write(ipr, '(3X,I6,6X,I2,4X,ES15.7)') i, prob%kode(3*i), prob%bc(3*i)
        end do

        if (prob%ln > 0) then
            read(inp, *) (prob%cx(i), prob%cy(i), i = 1, prob%ln)
        end if
    end subroutine read_and_echo_input

    subroutine echo_derived_constants(ipr, prob)
        integer,              intent(in) :: ipr
        type(poro_problem_t), intent(in) :: prob

        write(ipr, 110) prob%mat%e_young, prob%mat%nu_eff, prob%mat%xlame_eff, &
                        prob%mat%p_mod_eff, prob%mat%alpha_eff, prob%mat%eta_eff, &
                        prob%mat%beta_eff, prob%l_scale
110     format(//2X, 'DERIVED EFFECTIVE 2D POROELASTIC CONSTITUTIVE PARAMETERS:' / &
               4X, 'DRAINED YOUNG MODULUS E = 2*G*(1 + nu) =', ES15.7 / &
               4X, 'EFFECTIVE POISSON RATIO nu_eff         =', ES15.7 / &
               4X, 'EFFECTIVE LAME CONSTANT lambda_eff     =', ES15.7 / &
               4X, 'OEDOMETRIC MODULUS lambda_eff + 2*G    =', ES15.7 / &
               4X, 'EFFECTIVE BIOT COEFFICIENT alpha_eff   =', ES15.7 / &
               4X, 'POROELASTIC STRESS COEFF eta_eff       =', ES15.7 / &
               4X, 'BOUNDARY COUPLING FACTOR beta_eff      =', ES15.7 / &
               4X, 'LOGARITHMIC LENGTH SCALE L_scale       =', ES15.7 /)
    end subroutine echo_derived_constants

    subroutine write_full_report(ipr, prob, u_bound, t_bound, u_intern, q_intern, sig_intern)
        integer,              intent(in) :: ipr
        type(poro_problem_t), intent(in) :: prob
        real(dp),             intent(in) :: u_bound(:), t_bound(:)
        real(dp),             intent(in) :: u_intern(:, :), q_intern(:, :), sig_intern(:, :)

        integer  :: i, k
        real(dp) :: sum_fx, sum_fy, sum_mz, sum_qn

        write(ipr, '(A)') repeat('=', 80)
        write(ipr, '(2X,A)') 'STEADY-STATE POROELASTIC BEM RESULTS — BOUNDARY COLLOCATION NODES'
        write(ipr, '(A)') repeat('=', 80)

        write(ipr, '(/2X,A)') '1) PRIMARY FIELDS ON BOUNDARY (DISPLACEMENTS u_1, u_2 AND PORE PRESSURE p):'
        write(ipr, '(4X,A5,3X,A13,3X,A13,3X,A15,3X,A15,3X,A15)') &
            'ELEM', 'XM', 'YM', 'u_1', 'u_2', 'p'
        do i = 1, prob%ne
            write(ipr, '(4X,I5,2(3X,ES13.5),3(3X,ES15.7))') &
                i, prob%xm(i), prob%ym(i), &
                u_bound(3*i - 2), u_bound(3*i - 1), u_bound(3*i)
        end do

        write(ipr, '(//2X,A)') '2) SECONDARY FIELDS ON BOUNDARY (TOTAL TRACTIONS t_1, t_2 AND DARCY FLUX q_n):'
        write(ipr, '(4X,A5,3X,A13,3X,A13,3X,A15,3X,A15,3X,A15)') &
            'ELEM', 'XM', 'YM', 't_1', 't_2', 'q_n'
        sum_fx = 0.0_dp
        sum_fy = 0.0_dp
        sum_mz = 0.0_dp
        sum_qn = 0.0_dp
        do i = 1, prob%ne
            write(ipr, '(4X,I5,2(3X,ES13.5),3(3X,ES15.7))') &
                i, prob%xm(i), prob%ym(i), &
                t_bound(3*i - 2), t_bound(3*i - 1), t_bound(3*i)
            sum_fx = sum_fx + prob%elen(i) * t_bound(3*i - 2)
            sum_fy = sum_fy + prob%elen(i) * t_bound(3*i - 1)
            sum_mz = sum_mz + prob%elen(i) * (prob%xm(i) * t_bound(3*i - 1) - prob%ym(i) * t_bound(3*i - 2))
            sum_qn = sum_qn + prob%elen(i) * t_bound(3*i)
        end do

        write(ipr, '(/2X,A)') 'GLOBAL CONSERVATION / EQUILIBRIUM CHECKS OVER GAMMA:'
        write(ipr, '(4X,A,ES15.7)') 'Net force  int_Gamma t_1 dGamma          =', sum_fx
        write(ipr, '(4X,A,ES15.7)') 'Net force  int_Gamma t_2 dGamma          =', sum_fy
        write(ipr, '(4X,A,ES15.7)') 'Net moment int_Gamma (x1*t2 - x2*t1) dG  =', sum_mz
        write(ipr, '(4X,A,ES15.7/)') 'Net fluid  int_Gamma q_n dGamma          =', sum_qn

        if (prob%ln > 0) then
            write(ipr, '(A)') repeat('=', 80)
            write(ipr, '(2X,A)') 'STEADY-STATE POROELASTIC BEM RESULTS — INTERNAL DOMAIN POINTS'
            write(ipr, '(A)') repeat('=', 80)

            write(ipr, '(/2X,A)') '1) INTERNAL DISPLACEMENTS, PORE PRESSURE AND DARCY FLUID FLUXES:'
            write(ipr, '(3X,A4,5(2X,A13),2(2X,A13))') &
                'PT', 'X1', 'X2', 'u_1', 'u_2', 'p', 'q_1', 'q_2'
            do k = 1, prob%ln
                write(ipr, '(3X,I4,7(2X,ES13.5))') &
                    k, prob%cx(k), prob%cy(k), &
                    u_intern(1, k), u_intern(2, k), u_intern(3, k), &
                    q_intern(1, k), q_intern(2, k)
            end do

            write(ipr, '(//2X,A)') '2) INTERNAL TOTAL POROELASTIC STRESS TENSOR:'
            write(ipr, '(3X,A4,2(3X,A13),3(3X,A15))') &
                'PT', 'X1', 'X2', 'sigma_11', 'sigma_22', 'sigma_12'
            do k = 1, prob%ln
                write(ipr, '(3X,I4,2(3X,ES13.5),3(3X,ES15.7))') &
                    k, prob%cx(k), prob%cy(k), &
                    sig_intern(1, k), sig_intern(2, k), sig_intern(3, k)
            end do
        end if

        write(ipr, '(/A)') repeat('=', 80)
    end subroutine write_full_report

    subroutine write_tabular_results( &
        filebnd, fileint, prob, u_bound, t_bound, u_intern, q_intern, sig_intern &
    )
        character(len=*),     intent(in) :: filebnd, fileint
        type(poro_problem_t), intent(in) :: prob
        real(dp),             intent(in) :: u_bound(:), t_bound(:)
        real(dp),             intent(in) :: u_intern(:, :), q_intern(:, :), sig_intern(:, :)

        integer :: ibnd, iint, ios, i, k

        open(newunit=ibnd, file=trim(filebnd), status='replace', action='write', iostat=ios)
        if (ios /= 0) then
            write(stderr, '(A,A)') 'ERRO: Nao foi possivel criar o arquivo: ', trim(filebnd)
            error stop 1
        end if

        write(ibnd, '(A)') '# Boundary element results - 2D Linear Poroelastostatics BEM (POROSTATIC)'
        write(ibnd, '(A,I0,A,I0)') '# NE = ', prob%ne, ' | IPLANE = ', prob%mat%iplane
        write(ibnd, '(A)') '# Columns: elem  xm  ym  nx  ny  length  u1  u2  p  t1  t2  qn'
        do i = 1, prob%ne
            write(ibnd, '(I6,11(1X,ES17.9E3))') &
                i, prob%xm(i), prob%ym(i), prob%nx(i), prob%ny(i), prob%elen(i), &
                u_bound(3*i - 2), u_bound(3*i - 1), u_bound(3*i), &
                t_bound(3*i - 2), t_bound(3*i - 1), t_bound(3*i)
        end do
        close(ibnd)

        open(newunit=iint, file=trim(fileint), status='replace', action='write', iostat=ios)
        if (ios /= 0) then
            write(stderr, '(A,A)') 'ERRO: Nao foi possivel criar o arquivo: ', trim(fileint)
            error stop 1
        end if

        write(iint, '(A)') '# Internal point results - 2D Linear Poroelastostatics BEM (POROSTATIC)'
        write(iint, '(A,I0,A,I0)') '# LN = ', prob%ln, ' | IPLANE = ', prob%mat%iplane
        write(iint, '(A)') '# Columns: pt  x  y  u1  u2  p  q1  q2  sigma11  sigma22  sigma12'
        do k = 1, prob%ln
            write(iint, '(I6,10(1X,ES17.9E3))') &
                k, prob%cx(k), prob%cy(k), &
                u_intern(1, k), u_intern(2, k), u_intern(3, k), &
                q_intern(1, k), q_intern(2, k), &
                sig_intern(1, k), sig_intern(2, k), sig_intern(3, k)
        end do
        close(iint)
    end subroutine write_tabular_results

end module poro_io_mod


!===============================================================================
! PROGRAMA PRINCIPAL: Fluxo passo a passo do MEC Poroelastoestatico 2D
!===============================================================================
program porostatic
    use omp_lib,         only: omp_get_max_threads
    use poro_kinds_mod,  only: dp, stdout, stderr
    use poro_types_mod,  only: poro_problem_t, free_problem
    use poro_bem_mod,    only: init_material_constants, compute_boundary_geometry, &
                               assemble_gh_matrices, apply_boundary_conditions, &
                               recover_boundary_and_internal
    use poro_solver_mod, only: solve_poroelastic_system
    use poro_io_mod,     only: read_and_echo_input, echo_derived_constants, &
                               write_full_report, write_tabular_results
    implicit none

    character(len=256)   :: filein, fileout, filebnd, fileint
    integer              :: inp, ipr, ios, nargs, ndof, ln_alloc
    type(poro_problem_t) :: prob

    real(dp), allocatable :: g_mat(:, :)      ! Matriz de influencia G (3*NE x 3*NE)
    real(dp), allocatable :: h_mat(:, :)      ! Matriz de influencia H -> matriz A do sistema
    real(dp), allocatable :: rhs_sol(:)       ! Vetor lado direito f -> solucao x do sistema
    real(dp), allocatable :: u_bound(:)       ! Campos primarios no contorno [u_1, u_2, p]
    real(dp), allocatable :: t_bound(:)       ! Campos secundarios no contorno [t_1, t_2, q_n]
    real(dp), allocatable :: u_intern(:, :)   ! Primarios internos (3, LN): u_1, u_2, p
    real(dp), allocatable :: q_intern(:, :)   ! Fluxos internos de Darcy (2, LN): q_1, q_2
    real(dp), allocatable :: sig_intern(:, :) ! Tensoes totais internas (3, LN): s11, s22, s12

    ! 1. Definicao dos arquivos padrao de entrada e saida (sobrescrita opcional via CLI)
    filein  = 'porostatic2d.dat'
    fileout = 'saidaPoroEstatica.dat'
    filebnd = 'bound_results.dat'
    fileint = 'intern_results.dat'

    nargs = command_argument_count()
    if (nargs >= 1) call get_command_argument(1, filein)
    if (nargs >= 2) call get_command_argument(2, fileout)
    if (nargs >= 3) call get_command_argument(3, filebnd)
    if (nargs >= 4) call get_command_argument(4, fileint)

    open(newunit=inp, file=trim(filein), status='old', action='read', iostat=ios)
    if (ios /= 0) then
        write(stderr, '(A,A)') 'ERRO: Nao foi possivel abrir o arquivo de entrada: ', trim(filein)
        error stop 1
    end if

    open(newunit=ipr, file=trim(fileout), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
        write(stderr, '(A,A)') 'ERRO: Nao foi possivel criar o arquivo de saida: ', trim(fileout)
        error stop 1
    end if

    ! 2. Leitura da malha, conectividade, propriedades poroelasticas e condicoes de contorno
    call read_and_echo_input(inp, ipr, prob)
    close(inp)

    ! 3. Calculo das constantes constitutivas 2D efetivas e geometria dos elementos
    call init_material_constants(prob%mat)
    call compute_boundary_geometry(prob)
    call echo_derived_constants(ipr, prob)

    ! 4. Alocacao dinamica das matrizes e vetores reais do MEC
    ndof     = 3 * prob%ne
    ln_alloc = max(1, prob%ln)
    allocate(g_mat(ndof, ndof), h_mat(ndof, ndof))
    allocate(rhs_sol(ndof), u_bound(ndof), t_bound(ndof))
    allocate(u_intern(3, ln_alloc), q_intern(2, ln_alloc), sig_intern(3, ln_alloc))
    u_intern   = 0.0_dp
    q_intern   = 0.0_dp
    sig_intern = 0.0_dp

    write(stdout, '(A,A,A,A)') 'POROSTATIC (Fortran 2008): ', trim(filein), ' -> ', trim(fileout)
    write(stdout, '(A,I0,A,I0,A,I0,A,I0)') &
        'Elements: ', prob%ne, ' | Internal pts: ', prob%ln, &
        ' | IPLANE: ', prob%mat%iplane, ' | OpenMP max threads: ', omp_get_max_threads()

    ! 5. Montagem paralela de G e H (Kelvin + Laplace/Darcy + nucleos poroelasticos)
    call assemble_gh_matrices(prob, g_mat, h_mat)

    ! 6. Aplicacao das condicoes de contorno e escalonamento fisico das colunas -> A * x = f
    call apply_boundary_conditions(prob, g_mat, h_mat, rhs_sol)

    ! 7. Resolucao do sistema linear real via equilibracao bilateral e LAPACK DGESV
    call solve_poroelastic_system(prob, h_mat, rhs_sol)

    ! 8. Recuperacao de [u, t] no contorno e avaliacao de [u, q, sigma] nos pontos internos
    call recover_boundary_and_internal( &
        prob, rhs_sol, u_bound, t_bound, u_intern, q_intern, sig_intern &
    )

    ! 9. Gravacao do relatorio completo e das tabelas de contorno e pontos internos
    call write_full_report(ipr, prob, u_bound, t_bound, u_intern, q_intern, sig_intern)
    call write_tabular_results( &
        filebnd, fileint, prob, u_bound, t_bound, u_intern, q_intern, sig_intern &
    )

    ! 10. Encerramento e liberacao de memoria
    close(ipr)
    deallocate(g_mat, h_mat, rhs_sol, u_bound, t_bound, u_intern, q_intern, sig_intern)
    call free_problem(prob)

    write(stdout, '(A)') 'Steady-state poroelastic BEM analysis completed successfully.'
end program porostatic
