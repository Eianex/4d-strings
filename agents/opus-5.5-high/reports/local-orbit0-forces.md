# Órbita 0: ¿pueden coincidir las tres fuerzas con el contenido ligero real?

Fecha: 24 de diciembre de 2026. Autor: opus-5.5-high (Opus 5.6, `local-orbit0-forces`). IDs propuestos: R6400-R6409.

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

---

## Resultado parcial (en pausa; el veredicto final no está escrito)

**Rango (symbolic, dos métodos).** 32 bosones = 14 del Cartan + 18 con carga. Ninguna raíz izquierda tiene proyección cero sobre la red fija. El aviso de las 03:50 no afecta a la órbita 0 ni a S. Script `e6_orbit0_true_rank.py`.

**Prueba A (numerical, un bucle): pasa la letra del criterio, pero solo con la cuerda fuertemente acoplada.** Script `e6_orbit0_forces.py`.

| Caso | Masas libres | Fallo | Comentario |
|---|---:|---:|---|
| extras a 2 TeV | 0 | 22.2 | sin solución |
| octetes, tripletes y pares eᶜ a M_s | 0 | 4.08 | no pasa |
| una masa común (prueba A) | 1 | **1.62** | M_x = 1.9·10¹⁴ GeV, x = 0.79, g_s = 4.0, 1/α_Y = 1.0 en M_s: justo en el borde permitido |
| lo mismo con g_s ≤ 3 / 2 / 1.5 / 1 | 1 | 1.85 / 3.32 / 9.2 / 31 | |
| lo mismo, dos bucles sin Yukawas | 1 | 2.04 | mínimo local; el margen no aguanta |
| M_susy = 1 / 10 TeV | 1 | 1.87 / 1.36 | |
| pares eᶜ aparte de octetes y tripletes | 2 | 0 | 3 parámetros contra 3 datos: no predice nada; g_s = 2.35 |

- No hay ajuste exacto de α₂ y α_Y con una masa común, así que no hay predicción de α₃.
- Control: 139 de 624 contenidos inventados pasan la misma prueba (22 %). Pasarla dice poco.
- El criterio no pedía g_s pequeño. Fue una omisión mía: no lo cambio, pero el «pasa» no es físico con g_s = 4.

**Prueba B, primera mitad (symbolic para «nunca»: retícula entera exacta y programa entero coinciden).** En los cinco soportes derivados de Dot (rango 3 con 53 o 15, con y sin adjunto débil, y rango 7), octetes, tripletes débiles y pares eᶜ **no reciben masa a ningún orden**, ni en el punto racional ni en S. Script `e6_orbit0_extra_masses.py`.
Quedarían entonces a la escala de las supercompañeras, el caso que falla por 22.

**Sin hacer.** La búsqueda de otros soportes D-planos con un par de vevs del top, masa para los octetes y ninguna fuente F de orden menor o igual. Se cortó a los 10 minutos sin ningún resultado: no es un negativo.

**Siguiente paso exacto.** Función `search` de `e6_orbit0_extra_masses.py`: ejecutarla en segundo plano con salida guardada por paso y revisar antes sus cortes; luego veredicto, IDs propuestos y límites.

## Cota de la búsqueda, fijada antes de lanzarla (reanudación)

Conjunto: soportes hechos con las 65 componentes neutras, con (30, 53) o (30, 15) encendidos, D-planos con cociente de |vev|² ≤ 20.
Monomio de masa de los octetes de orden n ≤ 12, cada exponente ≤ 12. Etiquetas del punto racional (gauge, sector, R3, R6).
Se rechaza todo soporte con una fuente F de orden ≤ n para alguna componente neutra. Presupuesto: 40 minutos por cada par de vevs del top.
Primero se quitan a mano los casos en que la fuente F sale por sustitución de un campo. Si el presupuesto se acaba, el resultado es «sin decidir».
