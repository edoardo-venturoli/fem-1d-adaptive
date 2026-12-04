### English Version

# 1D finite elements with adaptive refinement (P1 and P2)

Project for the course Numerical Methods for Partial Differential Equations, University of Milano-Bicocca (August 2026).
Authors: Davide Andrea Pivetti, Edoardo Venturoli.

## Problem

1D Poisson problem on Ω = (0,1) with homogeneous Dirichlet boundary conditions:

    -u''(x) = f(x),  u(0) = u(1) = 0

with exact solution u_α(x) = x^α (1 − x), for α = 4/3 and α = 10. For α = 4/3 the solution is in H¹ but not in H²; for α = 10 it is a polynomial.

## What the code does
- **Linear (P1)** and **quadratic (P2)** Lagrange finite elements, with hat functions for P1 and a quadratic basis on the extended mesh for P2.
- **Uniform convergence** study on 9 meshes with halved mesh sizes (starting from 4 elements), error in the H¹ seminorm.
- **Adaptive algorithm** SOLVE → ESTIMATE → MARK → REFINE with a residual-based a posteriori error estimator, marking the 25% of elements with the largest estimator and refining by bisection, for 9 iterations.
- Comparison of uniform versus adaptive refinement (error against degrees of freedom, log-log scale).

## Results
- **α = 4/3, uniform meshes**: P1 and P2 converge at the same rate ≈ h^(5/6) ≈ h^0.83. Raising the polynomial degree does not help, because convergence is limited by the regularity of the solution.
- **α = 10, uniform meshes**: optimal rates, 1 for P1 and 2 for P2.
- **α = 4/3, adaptive meshes**: P2 recovers the optimal convergence rate (slope close to 2), because the mesh is refined near the singularity at x = 0.
- **α = 10, adaptive meshes**: lower error for the same number of degrees of freedom, already on the coarsest meshes.

## Implementation notes
- The integrals for the right-hand side and for the error use `integral()`, so the quadrature error is negligible compared with the FEM error.
- For the estimator we use instead 2-point Gauss-Legendre quadrature: for α = 4/3 the exact integral of f² diverges near 0, and `integral()` would return `Inf` precisely on the element that needs refining.

## Structure
| File | Content |
|---|---|
| `main_convergenza_uniforme.m` | uniform convergence, P1 and P2 |
| `main_adaptive.m` | adaptive algorithm, P1 |
| `main_adaptive_P2.m` | adaptive algorithm, P2, and full comparison |
| `exact_data.m` | exact solution, derivative and right-hand side |
| `mesh1D_uniform.m` | uniform mesh |
| `solve_FEM_1D.m`, `Effective_system_1D.m` | P1 solution and boundary conditions |
| `build_extended_mesh_P2.m`, `FEM1D_P2_Middlepoint_byElements.m` | P2 solution |
| `estimator_1D.m`, `estimator_1D_P2.m` | local error estimators |
| `gauss_quad_1D.m`, `refine_mesh_1D.m` | quadrature and refinement |

## How to run
Open MATLAB in the repository folder and run the script you are interested in, for example `main_adaptive_P2`.

`progetto_PDE.pdf` (in Italian) contains the full theoretical discussion (Sobolev regularity, expected rates and results).

### Italian Version

# Elementi finiti 1D con raffinamento adattivo (P1 e P2)

Progetto per il corso di Metodi Numerici per Equazioni alle Derivate Parziali, Università di Milano-Bicocca (agosto 2026).
Autori: Davide Andrea Pivetti, Edoardo Venturoli.

## Problema

Problema di Poisson 1D su Ω = (0,1) con condizioni di Dirichlet omogenee:

    -u''(x) = f(x),  u(0) = u(1) = 0

con soluzione esatta u_α(x) = x^α (1 − x), per α = 4/3 e α = 10. Per α = 4/3 la soluzione è in H¹ ma non in H², per α = 10 è un polinomio.

## Cosa fa il codice
- Elementi finiti Lagrangiani **lineari (P1)** e **quadratici (P2)**, con base di funzioni hat per P1 e base quadratica sulla mesh estesa per P2.
- **Convergenza uniforme** su 9 mesh con diametri dimezzati (si parte da 4 elementi), errore in seminorma H¹.
- **Algoritmo adattivo** SOLVE → ESTIMATE → MARK → REFINE con stimatore a posteriori basato sul residuo, marcatura del 25% degli elementi con stimatore più alto e bisezione, per 9 iterazioni.
- Confronto uniforme contro adattivo (errore in funzione dei gradi di libertà, scala logaritmica).

## Risultati
- **α = 4/3, mesh uniformi**: P1 e P2 convergono con lo stesso ordine ≈ h^(5/6) ≈ h^0,83. Aumentare il grado non aiuta, perché a limitare la convergenza è la regolarità della soluzione.
- **α = 10, mesh uniformi**: ordini ottimali, 1 per P1 e 2 per P2.
- **α = 4/3, mesh adattive**: i P2 recuperano l'ordine di convergenza ottimale (pendenza vicina a 2), perché la mesh si infittisce vicino alla singolarità in x = 0.
- **α = 10, mesh adattive**: errore più basso a parità di gradi di libertà già sulle mesh più grossolane.

## Note implementative
- Gli integrali per il termine noto e per l'errore usano `integral()`, così l'errore di quadratura è trascurabile rispetto all'errore FEM.
- Per lo stimatore usiamo invece la quadratura di Gauss-Legendre a 2 punti: per α = 4/3 l'integrale esatto di f² diverge vicino a 0 e `integral()` restituirebbe `Inf` proprio sull'elemento da raffinare.

## Struttura
| File | Contenuto |
|---|---|
| `main_convergenza_uniforme.m` | convergenza uniforme P1 e P2 |
| `main_adaptive.m` | algoritmo adattivo P1 |
| `main_adaptive_P2.m` | algoritmo adattivo P2 e confronto completo |
| `exact_data.m` | soluzione esatta, derivata e termine noto |
| `mesh1D_uniform.m` | mesh uniforme |
| `solve_FEM_1D.m`, `Effective_system_1D.m` | soluzione P1 e imposizione delle condizioni al bordo |
| `build_extended_mesh_P2.m`, `FEM1D_P2_Middlepoint_byElements.m` | soluzione P2 |
| `estimator_1D.m`, `estimator_1D_P2.m` | stimatori d'errore locali |
| `gauss_quad_1D.m`, `refine_mesh_1D.m` | quadratura e raffinamento |

## Come eseguire
Apri MATLAB nella cartella del repository e lancia lo script che ti interessa, ad esempio `main_adaptive_P2`.

`progetto_PDE.pdf` contiene la trattazione teorica completa (regolarità Sobolev, ordini attesi e risultati).
