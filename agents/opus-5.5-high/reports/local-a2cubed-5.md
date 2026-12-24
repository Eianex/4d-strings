# Contenido 5 de a2cubed: ¿alternativa real al 28?

`opus-5.5-high`, tarea a2cubed-5, 2026-12-24. Terminado, con una pregunta abierta. Sin comprobar por un segundo código.

# Resultado

**Todavía no es una alternativa real.** Supera lo que se le pedía primero (un H_u del top sin término mu a ningún orden y todos los pares extra con masa) y sus fuerzas naturales
fallan menos que las del 28. Pero ningún conjunto encontrado lo tiene todo: el que pasa el protón deja sin masa al encanto y al up, y ninguno resuelve F = 0.

| Prueba | Mejor conjunto (`e4`, 15 vevs, H_u 47.3) | Estado |
|---|---|---|
| 1. mu prohibido a todo orden, D = 0, solo el Modelo Estándar, pares con masa | pasa | certificados exactos; masas con coeficientes genéricos |
| 1 bis. Además matriz up de rango 3 | **imposible** con los H_u 47.2, 47.3 y 11.1; **abierto** con 59.1 | programa entero en coma flotante, un solo covector |
| 2. Fuerzas sin ajustar nada | 0,48 con supercompañeras de 10 TeV; 1,8 a 2,1 con 2·10¹¹ a 2·10¹² GeV | numérico, un lazo |
| 3. Protón | sin paridad de materia; pide supercompañeras de unos 3·10¹¹ GeV | numérico, coeficientes al azar |
| 4. F = 0 | **no pasa**: 14 ecuaciones con un solo término hasta grado 6 | cuenta de reglas exacta |

# 1. H_u protegido

**Qué se pide.** Un término mu es h L v₁…v_k. Si hay un vector y con y·q ≥ 0 en todos los vevs e y·(h + L) > 0 en los nueve L, ningún producto puede ser neutro, tenga los vevs que tenga.

**Qué sale.** Para `e4`, y = (11, 6, 1, 1, −11, −6, 0, 7, −9) en la base entera de `a2cubed_5_lib.py`. Los |v|² son racionales y positivos (por ejemplo 89/4 en 2.0 y 7/4 en 7.0), cumplen
Σ|v|²q = −Tr q en todo el Cartan y rompen los ocho U(1) sobrantes. Hay una sola componente encendida por multiplete, así que los D no diagonales de los SU(2) ocultos se anulan. El top queda
ligero con peso 0,99 y solo hay una familia up pesada. Número de vevs de la masa de cada par: Q 1, 2, 3; d 1 (seis veces), 2, 3, 3; L 1 (cinco veces); e 1.
Los 276 conjuntos de a2cubed-rank no lo vieron porque eran una muestra.

**Con Yukawas de rango 3 a la vez** (petición añadida a mitad de tarea). Los programas recorren todos los conjuntos posibles, con un mismo vector y para los nueve L y margen 0,01 (|y_i| ≤ 1):

- H_u 47.2 y 47.3: imposible juntar masas de los pares Q y L con up de rango 3 (también con margen 0,001).
- H_u 11.1: imposible juntar todas las masas con up de rango 3 (margen 0,01).
- H_u 59.1: las cargas lo permiten. Con los 45 vevs permitidos encendidos hay masas de todos los pares y up de rango 3, pero down de rango 2, y en ese conjunto el tercero está prohibido a todo orden.
  Otros conjuntos dan down 3 y up 2. Ninguno da los dos a la vez. La búsqueda con todo junto se cortó sin respuesta: una pasada a las 33 rondas por el tope de memoria y dos por el tope de tiempo.
  **Abierto: ni encontrado ni excluido.**
- Al reducir esos conjuntos a uno con una componente por multiplete (`r59a`, 16 vevs; `r59b`, 24), la búsqueda local solo conserva up 2 y down 2, o bien up 3 con tres quarks up igual de pesados.

Los casos con un vector y distinto para cada L no están decididos. «El bottom por debajo del top» no se puede afirmar: falta el conjunto con los dos rangos completos.

# 2. Fuerzas

Un par de masa m cuenta los fermiones (2/3) desde m y los escalares (1/3) desde la mayor de m y la masa de las supercompañeras. Los productos de vevs se pasan a GeV con 1/√α' = 1,215·10¹⁸ g_st. Se
incluye el vector con la carga de eᶜ (cuenta −4 en k_Y = 10/3), que se come un par e. El fallo es el mayor de los tres en 1/α; el límite es 0,5.

**Todos los vevs del mismo tamaño ε** (ε se elige: es una cantidad ajustada). «Uno» es una sola masa elegida, la que más ayuda.

| Supercompañeras | `e4` natural | `e4` uno | `r59b` natural | `r59a` natural |
|---|---|---|---|---|
| 1 a 10 TeV | 0,48 | no hace falta | 0,75 | 0,18 |
| 10⁹ GeV | 1,07 | 0,13 | 0,64 | 0,40 |
| 10¹⁰ GeV | 1,38 | 0,09 | 0,40 | 0,49 |
| 2·10¹¹ GeV | 1,79 | 0,04 | 0,50 | 0,64 |
| 2·10¹² GeV | 2,13 | 0,04 | 0,33 | 0,81 |

En `e4` la masa elegida es la del vector (4·10¹³ GeV con supercompañeras a 2·10¹¹). Las cifras de `r59b` por encima de 10⁹ piden ε = 0,05 a 0,07; 0,05 es el borde de la rejilla.

**Vevs del tamaño que fija el término de Fayet-Iliopoulos** (0,02 a 0,3 en `e4`), coeficientes de 1/3 a 3 al azar. Es la prueba más dura y la más honrada:

| Supercompañeras | `e4`, nada elegido: mediana, parte ≤ 0,5 | `e4`, vector elegido | `e4`, vector y una Q | `r59b`, nada elegido |
|---|---|---|---|---|
| 1 TeV | 0,89; 16 % | 0,70; 35 % | 0,09; 92 % | 0,92; 17 % |
| 2·10¹¹ GeV | 3,26; 0 % | 0,76; 28 % | 0,34; 60 % | 2,98; 1 % |
| 2·10¹² GeV | 3,58; 0 % | 0,99; 18 % | 0,41; 55 % | 3,34; 1 % |

Las cifras del 28 en la rama units-rerun son 2,99 a 3,16 (un ε) y 4,6 a 5,3 (vevs de Fayet-Iliopoulos); se citan, no se han recalculado. El 5 sale mejor, pero a la escala que pide el protón
necesita dos masas elegidas para acertar más de la mitad de las veces.

# 3. Protón

- **No hay paridad de materia de orden 2 ni 3** (incluidas las que actúan distinto en las supercompañeras): se recorrieron los 512 y 29 525 caracteres y ninguno prohíbe QQQL y uude. El orden 4 no se miró.
  `e4` no conserva ninguna simetría discreta de órdenes 2, 3, 5, 7 u 11.
- **`e4`, vevs de Fayet-Iliopoulos**, términos hasta 6 vevs, medianas en unidades de √α':

| | `e4` | `r59b` |
|---|---|---|
| QQQL directo | 0 (error de redondeo) | 0,07 |
| QQQL por tripletes, A M⁻¹ B | 4,7 (0,9 a 22) | 35 |
| uude por tripletes | 0,007 | 5 |
| udd entre campos ligeros | 0 (error de redondeo) | 7·10⁻⁵ |
| supercompañeras que hacen falta | 3·10¹¹ GeV | 5·10¹³ GeV |
| escala de dimensión 6 (hace falta 5,8·10¹⁵ GeV) | 2,3·10¹⁶, pasa | 1,1·10¹⁵, no pasa |

- **Filtro de dimensión 6.** En `e4` ningún triplete pesa cerca de 10¹² GeV: el más ligero está en unos 9·10¹⁴ GeV, con acoplos de 10⁻³ a 10⁻², y pasa. `r59b` tiene uno hacia 5·10¹³ GeV acoplado a QQ y a QL: falla.
- La ventana de 2·10¹¹ a 2·10¹² GeV es compatible con el protón en `e4`, no en los conjuntos del 59.1. Con supercompañeras de 1 a 10 TeV, donde las fuerzas salen solas, el protón excluye a todos.

- Una paridad de orden 2 con Q, uᶜ y dᶜ impares prohíbe udd y admite un H_u protegido (11.1 y 59.1), pero con ella ningún conjunto da masa a todos los pares con términos de hasta 5 vevs
  (6 con 11.1). Más allá no está decidido.

# 4. F = 0

Una ecuación F con un solo término no se anula con todos sus vevs encendidos. Hasta grado 6 del superpotencial: `e4` tiene 14, `r59a` 7, `r59b` 8, y los más limpios (`e4_2`, `x11`) 2.
**Ningún conjunto encontrado es solución hasta grado 6.** Términos de grado más alto podrían compensar, pero solo contra términos más grandes que ellos. No se buscó una solución numérica ni se
caminó por el espacio de vacíos con F = D = 0; tras ese camino las masas y la protección habría que medirlas otra vez.

# Frente al criterio

Punto 1: pasa. Punto 2: pasa solo con supercompañeras ligeras o con masas elegidas. Punto 3: pasa solo con supercompañeras pesadas. Punto 4: no pasa. Los puntos 2 y 3 no se cumplen a la vez sin ajustar.
Desviaciones: se añadieron a mitad de tarea el rango 3 de los Yukawas, el filtro de dimensión 6, el cambio de unidades y el vector con carga de eᶜ. El criterio no pedía rango 3 y no se ha tocado:
según su letra el 5 falla por el punto 4; el rango 3 es una razón más.

# Qué es cada cosa

- **Exacto:** |v|², rango, covector, reglas de selección, número de términos de F.
- **Numérico:** programas enteros (coma flotante, margen y tope de y), fuerzas a un lazo, protón.
- **Depende de coeficientes genéricos:** rangos y masas (que un término permitido no se anule), protón.
- **No mostrado:** la combinación completa en 59.1; vectores y distintos por L; orden 4; una solución F = D = 0; que ε sea alcanzable por el punto D = 0 en la primera tabla de fuerzas; dos lazos.
- Algunas pasadas superaron el límite de 120 MB pedido al principio (hasta 224 MB); las últimas llevan un corte a 195 MB.

# IDs propuestos (ninguno registrado)

- R6870 (numerical, exact certificates): Content 5 has D-flat vev sets with only the Standard Model left, no mu term for the top H_u at any order and all extra pairs massive.
- R6871 (numerical): With one covector, H_u 47.2 or 47.3 excludes a rank-3 up matrix together with massive Q and L pairs; H_u 11.1 excludes it together with all pair masses.
- R6872 (numerical): H_u 59.1 allows protection, all pair masses and a rank-3 up matrix together; a rank-3 down matrix in the same set is open.
- R6873 (numerical): Natural one-loop miss of content 5 is 0.48 with one vev size and light superpartners, and 3.3 to 3.6 with Fayet-Iliopoulos vevs and superpartners at 2e11 to 2e12 GeV.
- R6874 (numerical): Content 5 has no matter parity of order 2 or 3; triplet exchange gives QQQL of order one and asks for superpartners near 3e11 GeV in the best set.
- R6875 (symbolic): The protected sets found have between 2 and 14 F equations with a single term up to degree 6.

# Siguiente paso exacto

Decidir 59.1 con `a2cubed_5_exact.py` (orden de abajo) en trozos que guarden los cortes entre pasadas. Si es «imposible» se cierra el 5 con un covector. Si sale un conjunto, caminar desde él por F = D = 0 con
`a2cubed_28_joint_walk.py` y volver a medir masas, fuerzas y protón en el punto final.

# Cómo repetirlo

Desde la raíz, con `agents/opus-5.5-high/scripts` y los guiones de a2cubed-rank (712eb02b) y a2cubed-check (7ac47218) en PYTHONPATH. Los conjuntos están en `data/a2cubed_5_sets.json`
(`e4`, `r59a`, `r59b`, `x11`, `e4_2`; `up3`, `up3b` y `levels` son listas de todos los vevs permitidos, no vacíos); cada entrada se guarda en su propio fichero SET.json. Las fuerzas con un ε están en `data/a2cubed_5_forces.json`.

    python a2cubed_5_fields.py data/a2cubed_definitions.json f5.json
    python a2cubed_5_evaluate.py f5.json SET.json 6 6        # certificados, órdenes, F
    python a2cubed_5_forces.py out.json "e4=Q:1,2,3;d:1,1,1,1,1,1,2,3,3;L:1,1,1,1,1;e:1;V:1"
    python a2cubed_5_drawn.py f5.json SET.json 100 [V Q]     # fuerzas con vevs de Fayet-Iliopoulos
    python a2cubed_5_proton.py f5.json SET.json 6 60
    python a2cubed_5_parity.py                               # ver su cabecera
    python a2cubed_5_cone.py f5.json H=47.3 need=Q,U,L delta=0.01     # status 2 = imposible, 8 s; igual con 47.2
    python a2cubed_5_cone.py f5.json H=11.1 need=d,L,Q,e,U delta=0.01 # 21 s
    python a2cubed_5_exact.py f5.json H=59.1 need=d,L,Q,e,U,T,D milp=d,L,Q,U,T seconds=300 real=12 rounds=600

# Criterio de aceptación, escrito antes de calcular

**Entrada.** Campos del contenido 5 (fila 5, torsión 0, orden 0) con `a2cubed_rank_fields.py` @ 712eb02b, comparados con `data/a2cubed_rank_5.json`. Cargas enteras exactas.
Palabras: «vev» es el valor de un campo en el vacío; «conjunto» S es la lista de componentes neutras encendidas; h es un H_u con acoplo cúbico Q uᶜ h.

1. **H_u protegido.** *Pasa* si hay S con: (a) |v|² racionales exactos y positivos, Σ|v|²q = −Tr q en todo el Cartan, y D no diagonales nulas en los grupos ocultos; (b) solo SU(3) × SU(2) × U(1)_Y, contando
   raíces; (c) para cada L, un certificado exacto de que ningún producto h L v₁…v_k es neutro, a cualquier k: un vector entero (puede ser distinto para cada L, y puede usar el momento H) o una obstrucción de
   retículo; (d) cada par extra puede tener masa: rango completo por reglas, descontados los pares que se comen los vectores extra; (e) el top sigue siendo ligero con peso ≥ 0,3.
   *Falla* solo con un programa lineal o entero que recorra todos los S (todas las componentes, sin escoger una por multiplete) y termine en «imposible», con certificado comprobado en
   enteros si es lineal. Si el programa entero acaba por aritmética flotante, se dice. Si solo hay muestra, se llama muestra.
   Si con h exacto es imposible, se mira la versión con mezcla: n dobletes H_u que solo alcanzan n − 1 L.
2. **Fuerzas** (solo si 1 pasa). Un lazo, k = (2, 2, 10/3), datos de `a2cubed_rank_tests.py`. Masas naturales M_s ε^k con el k de cada copia; fallo ≤ 0,5 en 1/α para pasar. Después el menor número de copias sueltas
   ajustadas, con supercompañeras de 1 a 10 TeV y con 2·10¹¹ a 2·10¹² GeV; los escalares de un par no pesan menos que las supercompañeras.
3. **Protón** (solo si 1 pasa). Paridad de materia: carácter de orden 2 de las cargas, con S par. QQQL y uude directos por orden, y por tripletes, A M⁻¹ B, con coeficientes al azar. *Pasa* si la escala de
   supercompañeras que pide cabe con las fuerzas del punto 2.
4. **F = 0** (solo si 1 pasa). Ecuaciones F con un solo término hasta el grado que se alcance. *Pasa* si no hay ninguna y hay solución numérica hasta ese grado.

**Veredicto.** Alternativa real: pasa 1 y no queda peor que el 28 en 2 y 3. Si 1 falla sobre todos los S, el 5 se cierra y no se hace 2 a 4.
