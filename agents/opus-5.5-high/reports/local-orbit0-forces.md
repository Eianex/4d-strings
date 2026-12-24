# Órbita 0: ¿pueden coincidir las tres fuerzas con el contenido ligero real?

Fecha: 24 de diciembre de 2026. Autor: opus-5.5-high (Opus 5.6, `local-orbit0-forces`). IDs propuestos: R6400-R6409.

## Resultado

**No, dentro de lo examinado.** La prueba A (números) pasa solo sobre el papel, con la cuerda fuertemente acoplada. La prueba B (reglas de selección) falla:
los vevs del top de Dot no dan masa a octetes, tripletes débiles y pares eᶜ, y sin esa masa las fuerzas fallan por 22 unidades.

### 1. Rango y niveles
Niveles k₃ = k₂ = 2, k_Y = 10/3 (R6001). Hay 32 bosones gauge = 14 del Cartan + 18 con carga. *symbolic*, dos métodos: función de partición exacta, y lista de
las 168 raíces izquierdas, ninguna con proyección cero sobre la red fija. El aviso de las 03:50 no afecta a la órbita 0 ni a S.

### 2. Contenido ligero
MSSM + 2 octetes + 2 tripletes débiles + 2 pares eᶜ + 3 pares 5 + 5̄ (modelo S, R6090). Los 3 pares 5 + 5̄ están protegidos por U(1)′ (`model-s.md`).
Los coeficientes de un bucle son b(3, 2, Y) = (6, 8, 20). En el punto racional hay además multipletes emparejables, que se suponen a M_s.

### 3. Prueba A: las fuerzas (*numerical*, un bucle)

| Caso, supercompañeras a 2 TeV | Masas libres | Fallo | Comentario |
|---|---:|---:|---|
| todos los extras a 2 TeV | 0 | 22.2 | sin solución |
| octetes, tripletes y pares eᶜ a M_s | 0 | 4.08 | no pasa |
| **una masa común (prueba A)** | 1 | **1.62** | M_x = 1.9·10¹⁴ GeV, g_s = 4.0, 1/α_Y(M_s) = 1.0, en el borde permitido |
| lo mismo con g_s ≤ 3 / 2 / 1.5 / 1 | 1 | 1.85 / 3.32 / 9.2 / 31 | |
| lo mismo, dos bucles sin Yukawas | 1 | 2.04 | mínimo local |
| supercompañeras a 1 / 10 TeV | 1 | 1.87 / 1.36 | |
| pares eᶜ con masa propia | 2 | 0 | M = 4·10¹⁷ y 5.5·10¹⁴ GeV, g_s = 2.35 |

- **Recuento.** Los datos son 3. La fuerza de la cuerda siempre es libre. Con una masa hay 2 parámetros; con dos masas hay 3, y el ajuste no predice nada.
- Con una masa común no hay ajuste exacto de α₂ y α_Y, así que tampoco predicción de α₃.
- Control: 139 de 624 contenidos inventados (22 %) pasan la misma prueba. Pasarla dice poco.
- **El criterio estaba mal puesto en un punto:** no exigía g_s pequeño. No lo cambio, pero con g_s = 4 la fórmula de un bucle no es fiable.
- Dos métodos: programa lineal, y malla con integración numérica (1.620 en el mismo punto; 1.631 en la malla).

### 4. Prueba B: las masas

**Soportes publicados de Dot** (rango 3 con 53 o 15, con y sin adjunto débil; rango 7). Ninguna de las tres clases recibe masa, **a ningún orden**, ni en el
punto racional ni en S. *symbolic*: prueba exacta en la retícula entera; un programa entero da lo mismo. No he examinado los dos soportes de rango 8.

**Otros soportes.** Una masa de octetes se acompaña casi siempre de una fuente F:
- Masa 17·17 o 55·55 con Vⁿ: Vⁿ tiene las etiquetas de W, y cada campo de V recibe una fuente de orden n − 1. (17 y 55 son los dos octetes.)
- Masa 17·55 en S: el campo neutro 47 recibe una fuente de orden n.
- Masa 17·55 en el punto racional: igual si V contiene uno de 24 componentes con pareja desplazada 3 en el sector. Quedan 41 componentes y n ≥ 7.
  *symbolic* a nivel de etiquetas, con coeficientes generales no nulos.
- Con esas 41, **no hay ningún soporte D-plano** que dé masa a los octetes sin una fuente F de orden igual o menor. *numerical*, programa entero en coma flotante:
  «imposible» para los dos pares del top con la cota fijada (n ≤ 12). Ampliado después: n ≤ 20, y también **sin exigir el top**. Tardó 1 a 2 minutos por caso, sin agotar el tiempo.

Como los tripletes débiles 16 y 54 tienen las mismas etiquetas que los octetes 17 y 55, lo mismo vale para ellos.

### 5. Qué no se demuestra
- Un vacío donde varias fuentes F se cancelen entre sí (F = 0 no trivial) sigue abierto. No es un no-go de la órbita 0.
- La búsqueda usa un solo programa y cocientes de |vev|² ≤ 20. La condición D no diagonal no se impone; imponerla solo quitaría soportes.
- No entran los umbrales de cuerda. Un toro grande puede tapar el hueco (R6044), pero es otro parámetro libre.
- Si las supercompañeras son pesadas, vale R6040: α₁⁻¹ falla por 10.7 con una sola masa común.
- La ruptura de supersimetría puede dar masa a octetes y tripletes, del orden de la de los gauginos (R6043, heuristic). A 2 TeV eso es el caso que falla por 22.

### 6. Relación con resultados anteriores
No contradice ningún R-ID. R6042 (un triplete y un octete libres) es un ajuste con tantas incógnitas como datos. Las amplitudes de #826 no se discuten.

### 7. Títulos propuestos
- **R6400** (symbolic) *Orbit 0 has no gauge boson beyond the rank-14 Cartan and 18 charged roots: no left root projects to zero on the invariant lattice.*
- **R6401** (numerical) *Model S content, superpartners at 2 TeV, one common mass for octets, weak triplets and charge-one pairs: least one-loop miss 1.62 units of 1/alpha at g_s = 4.0, and 3.3 for g_s <= 2.*
- **R6402** (numerical) *Same content with all extras at 2 TeV misses by 22 units; with two free masses it fits exactly and predicts nothing. 22 % of 624 invented contents pass the one-mass test.*
- **R6403** (symbolic) *On the rank-3 and rank-7 D-flat supports of #826 octets, weak triplets and charge-one pairs have no mass term at any order.*
- **R6404** (symbolic, labels, generic coefficients) *Orbit 0 on a generic plane-3 torus: an octet or weak-triplet mass at order n implies an F source of order at most n.*
- **R6405** (numerical) *Orbit 0 at the rational point: no D-flat support with |vev|^2 ratio up to 20 allows an octet mass of order n <= 20 without a neutral F source of order at most n.*

### 8. Siguiente paso exacto
Solo merece la pena si se quiere rescatar la órbita 0: buscar soluciones F = 0 con cancelación entre monomios, en soportes con W de orden 3 a 5 y el top encendido.
Prioridad baja: aun con esas masas, las fuerzas piden g_s > 2 o una segunda masa libre.

### 9. Reproducir
    PYTHONPATH="src;agents/opus-5.5-high/scripts" python agents/opus-5.5-high/scripts/e6_orbit0_true_rank.py      # 3 min
    ... e6_orbit0_forces.py          # 3 min
    ... e6_orbit0_extra_masses.py    # 6 min; con [labels.pkl] --controls para n <= 20 y sin top
Datos: `data/e6_orbit0_forces.json`, `data/e6_orbit0_extra_masses.json`. `ruff` limpio; no he ejecutado pytest.

---

## Lo que ya estaba contestado (leído antes de calcular)

- R6001: niveles k₃ = k₂ = 2, k_Y = 10/3 (así que k_Y/k₂ = 5/3).
- R6040: todos los extras y las supercompañeras a una misma masa alta: α₁⁻¹ falla por 10.7.
- R6042: un triplete débil y un octete con masas libres, el resto a la escala de cuerda: encaja, pero es un ajuste con tantas incógnitas como datos.
- R6044 y comentarios de Dot en #827: un volumen grande del plano 3 tapa el hueco. También es una incógnita libre más.
- Falta: supercompañeras a una escala fijada, los extras que las reglas de selección obligan a ser ligeros, y un recuento honesto de masas libres.

## Criterio, escrito antes de calcular

**Entradas.** Un bucle. Datos: 1/α₃ = 8.47, 1/α₂ = 29.58, 1/α_Y = 98.37 en M_Z (Y(eᶜ) = 1). Supercompañeras y segundo doblete de Higgs a
**M_susy = 2 TeV**, fijo. Relación M_s = 5.27·10¹⁷ GeV · √(4π/x), con 1/α_i(M_s) = k_i x. Sin umbrales de cuerda.
Contenido: el del modelo S (R6090, R6093): MSSM + 2 octetes, 2 tripletes débiles, 2 pares eᶜ y 3 pares 5 + 5̄.
Los 3 pares 5 + 5̄ van a M_susy, porque U(1)′ los protege en todo vacío supersimétrico (`model-s.md`).

**Fallo.** El mayor de |1/α_i(predicho) − 1/α_i(medido)| en i = 3, 2, Y, minimizado sobre lo libre.

**Prueba A (números).** Libre: x y **una sola** masa M_x, común a octetes, tripletes y pares eᶜ, entre M_susy y M_s.
Son 2 parámetros contra 3 datos: queda una predicción. *Pasa* si el fallo es ≤ 2 y todas las 1/α son ≥ 1 hasta M_s.
Se dan también, sin que cambien el veredicto: cero masas libres (extras a M_susy, o a M_s); dos masas libres (3 parámetros contra 3 datos, no
predice nada); M_susy de 1 y 10 TeV; el error estricto en α₃ ajustando exactamente las otras dos; dos bucles.

**Prueba B (reglas de selección).** ¿Permiten los vevs que encienden el top de Dot (#826) una masa para octetes, tripletes y pares eᶜ, y a qué orden?
*Pasa* si en algún soporte D-plano con un par de vevs de Dot las tres clases reciben masa a algún orden sin una fuente F de orden menor o igual.
Se examinan los cuatro soportes publicados de Dot de rango 3 y 7.

**Veredicto.** «Sí» solo si pasan A y B. Si A pasa y B no: los números encajan con una masa puesta a mano, y el modelo no la da.

**Control de lo que vale «2 unidades».** Fracción de contenidos inventados (0 a 4 octetes, tripletes, pares eᶜ y pares de dobletes) que pasan A.
Si es grande, pasar A dice poco.

**Rango.** Antes de nada, contar los bosones gauge neutros más allá del Cartan de rango 14 (aviso de las 03:50). Si hay alguno, se identifica primero.

## Cota de la búsqueda, fijada antes de lanzarla (reanudación)

Conjunto: soportes hechos con las 65 componentes neutras, con (30, 53) o (30, 15) encendidos, D-planos con cociente de |vev|² ≤ 20.
Monomio de masa de los octetes de orden n ≤ 12, cada exponente ≤ 12. Etiquetas del punto racional (gauge, sector, R3, R6).
Se rechaza todo soporte con una fuente F de orden ≤ n para alguna componente neutra. Presupuesto: 40 minutos por cada par de vevs del top.
Primero se quitan a mano los casos en que la fuente F sale por sustitución de un campo. Si el presupuesto se acaba, el resultado es «sin decidir».
