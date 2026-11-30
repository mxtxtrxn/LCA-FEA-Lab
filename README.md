# LCA-FEA-Lab

Motor propio de elementos finitos no lineal, en C++17, para simulación biomecánica **sintética** del ligamento cruzado anterior (LCA). No es una herramienta clínica y no usa datos de pacientes: la geometría, la orientación de las fibras de colágeno, los ángulos de inserción y la pretensión se generan de forma procedural con semillas fijas.

Estado actual: **Fase 1 completa** (cinemática y leyes constitutivas de punto material, ver «Formulación constitutiva» abajo). **Fase 2 en curso**: elemento isoparamétrico Hex8 (funciones de forma, Jacobiano, cuadratura de Gauss) implementado y verificado; faltan Tet4, ensamblaje y el solucionador Newton-Raphson. Todo verificado con `ctest` en verde. Las fases 3 y 4 y el visor web siguen sin código. El proyecto sigue pendiente de su propia aprobación.

## Objetivo

Implementar desde cero la cinemática, las leyes constitutivas, la cuadratura, el ensamblaje y el solucionador no lineal necesarios para simular el LCA bajo un escenario tipo Lachman o cajón anterior. La meta de largo plazo es sustituir corridas repetidas de FEA por un modelo sustituto pequeño entrenado solo con datos sintéticos, midiendo latencia en CPU sin hacer promesas de uso clínico real.

## Alcance previsto por fases

- **Baseline y contrato de datos:** verificar el toolchain offline, decidir el formato CSV/JSON de salida y confirmar que no entren datos reales de salud al repositorio.
- **Fase 1 — punto material:** cinemática de Lagrange total (`F`, `C`, `J`, `I1`, `I4`) y leyes hiperelásticas HGO / Veronda-Westmann con refuerzo exponencial de fibras, con *split* volumétrico/isocórico totalmente desacoplado (ver «Formulación constitutiva» abajo) y verificación de la tangente por diferencias finitas.
- **Fase 2 — elemento y solver:** funciones de forma isoparamétricas Hex8 (listo) y Tet4 (pendiente), cuadratura de Gauss (lista para Hex8), ensamblaje disperso, Newton-Raphson, condiciones de Dirichlet y Neumann, *patch test* y benchmarks de tracción uniaxial y corte simple — todo lo demás pendiente.
- **Fase 3 — ligamento sintético:** malla procedural del LCA, campo sintético de fibras y escenario de desplazamiento tipo Lachman.
- **Fase 4 — aceleración y sustituto:** paralelización del ensamblaje con OpenMP si el compilador lo soporta, y modelo POD/SVD + MLP pequeño sobre el banco sintético, con medida de latencia en CPU.
- **Cierre:** robustez, documentación, capturas y notas para el revisor.

## Arquitectura modular prevista

La implementación se hará módulo por módulo, sin generar todo el proyecto de una vez:

- `src/kinematics.hpp` — tensores `F`, `C`, invariantes y operaciones tensoriales.
- `src/constitutive.hpp` — energía `Psi`, esfuerzo `S`, tangente `C` y esfuerzo de Cauchy.
- `src/elements.hpp` — funciones de forma, jacobianos y puntos de Gauss.
- `src/assembler.hpp` — ensamblaje de `K_T` y `f_int`.
- `src/solver.hpp` — Newton-Raphson incremental y condiciones de frontera.
- `src/surrogate_ai.py` — reducción POD y modelo sustituto pequeño.
- `tests/test_unit_cube.cpp` — validación física y convergencia.
- `dashboard/` — visor web estático o servido con la librería estándar de Python.

`src/kinematics.hpp`, `src/constitutive.hpp` (Fase 1) y `src/elements.hpp` (Fase 2, solo Hex8 por ahora) ya existen; el resto de las rutas de arriba son una guía de diseño para los pasos siguientes y **todavía no existen como archivos**.

## Formulación constitutiva (Fase 1)

`src/kinematics.hpp` y `src/constitutive.hpp` implementan un *split* multiplicativo de Flory, `F = J^(1/3) F_bar`, con parte isocórica `C_bar = J^(-2/3) C` e invariantes desacoplados:

- `I1_bar = J^(-2/3) I1`
- `I4_bar = J^(-2/3) I4`

La energía se separa en una parte puramente volumétrica y una puramente isocórica, `Psi(C) = Psi_vol(J) + Psi_bar(I1_bar, I4_bar)`, con:

- `Psi_vol(J) = (K/2)(J-1)^2` — penalización de (casi) incompresibilidad, función solo de `J`.
- `Psi_bar = (mu/2)(I1_bar - 3) + (k1/2k2)[exp(k2·<I4_bar - 1>^2) - 1]` — matriz neo-Hookeana más fibra exponencial tipo HGO, con el paréntesis de Macaulay `<I4_bar - 1>` evaluado sobre el **estiramiento isocórico** de la fibra (no el estiramiento bruto `I4`), como es práctica estándar en HGO/GOH: las fibras cargan tensión según su estiramiento libre de dilatación volumétrica.

Este desacople evita que la penalización volumétrica contamine la respuesta isocórica (y viceversa) — justo el efecto que había que resolver antes de construir elementos y ensamblaje en la Fase 2, para reducir el riesgo de *locking* volumétrico. El esfuerzo `S` y la tangente material de 4º orden `C` se derivan analíticamente con la regla de la cadena a través de `C_bar(C)` y el operador desviador lagrangiano `DEV[X] = X - (1/3)(X:C) C^-1`; la derivación completa (y su verificación cruzada) está documentada como comentario en `src/constitutive.hpp`. La tangente se validó por diferencias finitas centradas sobre varios `F` sintéticos (incluida una fibra en dirección oblicua), con **963/963 aserciones en verde en 25 casos** (`ctest --test-dir build --output-on-failure`; el subconjunto de Fase 1, sin los 8 casos de Hex8/cuadratura, suma 873 aserciones).

Nota conocida: el paréntesis de Macaulay hace que `Psi_bar` sea C¹ pero no C² exactamente en `I4_bar = 1` (el estado de referencia, donde toda fibra está en su longitud natural): el esfuerzo es continuo ahí, pero la tangente tiene un salto acotado de tamaño `4*k1`. Es una propiedad esperada del modelo — documentada y probada explícitamente en `tests/test_material_point.cpp` — no un defecto de la implementación.

## Stack previsto

- C++17, CMake y CTest, compilado con gcc o clang en el escritorio Linux.
- Eigen 3.4.0 (MPL-2.0) y doctest 2.4.11 (MIT) ya están vendorizados bajo `external/`, para no depender de `apt-get` ni de internet.
- Python 3 de la librería estándar para el servidor local del visor.
- HTML, CSS y JavaScript plano en Chrome, sin CDN, frameworks ni base de datos.
- NumPy y scikit-learn solo si ya están disponibles offline, para el modelo sustituto pequeño.
- Quedan fuera de alcance FEBio, Abaqus, Ansys, FEniCS, GPU, CUDA, JAX, PyTorch, MeshGraphNet, PINN, Docker, ParaView y toolkits nativos de interfaz.

## Datos, unidades y límites

- Unidades consistentes: mm, N y MPa.
- Solo datos analíticos o sintéticos con semillas fijas.
- No se usarán imágenes clínicas, geometrías de pacientes, historiales médicos ni datos personales, de menores, empleador o clientes.
- No se compartirán credenciales, tokens ni contraseñas.
- La interfaz será una app web abierta en Chrome; el escritorio no tiene internet, GPU, Docker, sonido ni gestores de paquetes del sistema.

## Aprobación

Este proyecto es independiente de los otros trabajos y necesita su **propia aprobación**, su propio reporte de uso de IA y su propio workspace antes de iniciar cualquier sesión. Antes de cada sesión: **New** en Labelbox, luego Hubstaff, y recién después abrir el workspace. Todo el texto que se envíe a Labelbox debe ser reescrito por el autor con sus palabras.

## Licencia

MIT. Ver `LICENSE`. Los componentes de terceros que se vendoricen conservarán sus propias licencias y se anotarán aquí y en `LICENSE` cuando se añadan.
