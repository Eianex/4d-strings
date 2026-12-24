# Z₃ × Z₆ con una rotación derecha extra: tres familias con SU(3) × SU(2) separados

`opus-5.5-high`, tarea z3xz6, 2026-12-24. Datos: `data/z3xz6.json`. Programas: `scripts/z3xz6_*.py`.

## Respuesta

**Con el giro Z6-I (o Z6-II) a la derecha, no: el elemento de orden 3 que se pedía no existe** en la red derecha E₆.
**Con el giro derecho Z₃ (θ de orden 6 a la izquierda y 3 a la derecha), sí:** tres modelos N = 1 confirmados con
exactamente tres familias netas, ningún exótico neto, SU(3) × SU(2) × U(1)_Y fuera de todo SU(5), sin taquiones. Dos de ellos
tienen k_Y = 10/3, es decir k_Y/k₂ = 5/3. Esa segunda lectura es la única extensión admitida en el criterio, antes de calcular.

Precio: los tres tienen pares extra, parte con carga eléctrica fraccionaria, y las fuerzas a un lazo **solo** cuadran si
esos pares reciben masas distintas y adecuadas. No he calculado esas masas ni un vacío.

## Paso 1: qué rotaciones hay (`symbolic`, enumeración completa de W(E₆), 51 840 elementos)

| giro derecho | centralizador | de orden 3 | nuevos con N ≥ 1 |
|---|---|---|---|
| Z6-I | 72 | 26 | **0** |
| Z6-II | 36 | 8 | **0** |
| Z3 | 648 | 98 | 24, tipo (0, 1/3, −1/3) |
| control: Z6-I en la red A₂³ | – | – | 6 |

Razón: θ³ = (1/2, 1/2, 0) exige que E₆ cortada por dos planos sea D₄ (determinante 4); φ = (1/3, −1/3, 0) exige A₂ + A₂
(determinante 9) en los mismos planos. No puede ser las dos cosas. Vale para toda red cuya parte derecha sea
exactamente E₆; no para otras. Con parte derecha A₂³ sí existe: `z3xz6_new_lattice.py` da una red (22,6) par y
autodual explícita donde el Z6-I verdadero y φ conmutan. **No he contado ningún modelo en ella.**

## Paso 2: izquierda

φ actúa a la izquierda como un desplazamiento puro s de orden 3 (`symbolic`, para la parte conexa: φ debe ser trivial sobre
L*/L). Condiciones: 3 s² entero, 6 h·s entero; torsión discreta κ en Z₃. Las constantes de los sectores nuevos salen de
la clausura modular, no de un ajuste: con el signo contrario aparece quiralidad mezclada y se descarta.

## Paso 3: índice

El φ conserva exactamente uno de los tres planos por carga en el sector sin torcer (`symbolic`): un tercio exacto del modelo
padre. Los padres vistos tienen 0, 6, 12 o 24 familias (R6328), así que ese tercio es par; el número impar viene de los
sectores donde φ actúa.

Muestra 1, con reglas fijas (niveles 2 y 2, F² = 4, cargas enteras): 36 000 sorteos (27 000 sin y 9 000 con un desplazamiento
extra de orden 2). Familias completas fuera de SU(5): solo 0, 2, 4, 6, 8, 12; **ninguna vez tres**. Dentro de SU(5) hay
tres en unos pocos por ciento, sin adjunto que lo rompa. `numerical`, muestra, no lista completa.

Muestra 2, cualquier nivel e hipercarga libre (cargas fraccionarias permitidas si van en pares), 1 000 sorteos por caso:

| caso | candidatos | espectros distintos | con hipercarga de tres familias netas |
|---|---|---|---|
| A | 46 | 35 | 19 |
| B | 64 | 32 | 14 |

En 31 de los 35 espectros de A y en 12 de los 32 de B la búsqueda de hipercarga (k_Y ≤ 26/3) paró antes de agotarse:
puede haber lecturas mejores. Las dos muestras no se contradicen: la primera no admitía pares de carga fraccionaria.

## Paso 4: los tres confirmados

| | A fila 6 | B fila 10 | A fila 35 |
|---|---|---|---|
| grupo no abeliano (nivel) | A1(1) A1(2) A2(2) | A1(2) A1(2) A2(2) A3(1) | A1(1) A1(1) A1(2) A2(2) |
| k₃, k₂, k_Y | 2, 2, 10/3 | 2, 2, 10/3 | 2, 2, 16/3 |
| vectores cargados + neutros | 10 + 14 | 22 + 14 | 12 + 14 |
| vectores con carga del Modelo Estándar, fuera de él | 0 | 0 | 0 |
| pares extra Q, u, d, e | 0, 0, 4, 5 | 2, 0, 7, 0 | 0, 3, 8, 15 |
| pares (L, L̄), uno sería el de Higgs | 8 | 9 | 14 |
| tripletes de SU(2) | 1 | 0 | 1 |
| pares con carga fraccionaria (3; 3,2; 2; 1) | 7; 0; 7; 23 | 6; 2; 6; 28 | 0; 0; 1; 22 |
| fermiones zurdos cargados | 294 | 330 | 300 |
| motor menos índice | 0 | 0 | 0 |
| N; taquiones | 1; 0 | 1; 0 | 1; 0 |
| Green–Schwarz; clausura | <1e-17; 8e-15 | <1e-17; 9e-15 | <1e-18; 8e-15 |

Los dos métodos son el índice por carga (`z3xz6_index.py`) y el motor modular exacto con dos rotaciones
(`z3xz6_engine.py`), comparados carga a carga en todos los fermiones zurdos cargados. Ambos los he escrito yo y comparten la
red y los desplazamientos: **no es una comprobación de otro agente.** Los vectores se cuentan en todos los sectores, también
torcidos y neutros. Y no es anómala (≤ 2e-6, precisión con que está guardada).

El grupo sobrante se puede romper por carga: si todos los escalares neutros del Modelo Estándar toman valor, quedan 8 raíces
y rango 4, justo SU(3) × SU(2) × U(1). **No está mostrado** que ese valor sea plano en D y en F.

### Criterio

| punto | resultado |
|---|---|
| tres familias netas, sin exóticos netos | cumplido |
| fuera de SU(5), todos los vectores contados | cumplido |
| anomalías, Green–Schwarz, taquiones, N | cumplido |
| dos métodos | cumplido en tres modelos; los otros 30 espectros solo por índice |

## Fuerzas a un lazo, con el contenido ligero real

`numerical`, `z3xz6_forces.py`; sin umbrales de cuerda. Fallo = mayor diferencia en 1/α.

| | A fila 6 | B fila 10 | A fila 35 |
|---|---|---|---|
| nada extra bajo M_s, supercompañeras a 2 TeV | 3,6 | 3,6 | 10,4 |
| todos los pares extra a una misma masa | 3,6 (no ayuda) | 2,9 | 10,4 (no ayuda) |
| una masa libre por tipo, 1/α de cuerda | exacto, hasta 14,5 | exacto, hasta 14,5 | exacto solo hasta 4,05 |
| igual, triplete de color ≥ 10¹⁶ GeV y fraccionarios ≥ 10¹² | exacto, 5,1 a 14,5 | exacto, hasta 14,5 | falla por 7,5 |

Con k_Y = 10/3 es **posible**, no predicho: hay unas ocho masas libres para tres números. La solución de ejemplo usa
tripletes de color fraccionarios hacia 10¹³ GeV. La fila 35 obliga a acoplo fuerte y queda peor. Programa lineal y fórmula de
facetas coinciden a 1e-6.

> **Nota de integración, 24 de diciembre de 2026.** La columna de B fila 10 supone un vacío supersimétrico con el Modelo Estándar intacto, y ese vacío no existe: ninguna combinación de campos neutros cancela su término de Fayet–Iliopoulos (R6502, [`local-z3xz6-check.md`](local-z3xz6-check.md)). A fila 6 sí tiene direcciones planas en D.

## Qué no está mostrado

* Vacío, planitud, masas de los pares, Yukawas, protón. Partículas fraccionarias: la más ligera sería estable si no se
  confina; hay que ver que todas ganen masa.
* Las dos muestras no son listas completas. Ninguna excluye modelos mejores.
* Otras redes derechas (rango 12 y 10 de quotient-three) no se han mirado.

## Relación con el registro

No contradice ningún R-ID que yo conozca. R6187 (ningún modelo de tres) habla del giro derecho Z6-I y cargas enteras;
aquí el giro derecho es Z₃ y hay cargas fraccionarias en pares. R6188 (SU(5) sin adjunto) se repite aquí en la muestra 1.

## Títulos propuestos

* R6470 (symbolic): *No order-3 element of W(E6) outside the powers of the twist commutes with Z6-I or Z6-II and keeps N >= 1;
  with right lattice A2^3 it exists.*
* R6471 (numerical): *Index of the Z3 x Z6 quotient with right twists Z3 and (0, 1/3, -1/3), equal to an exact two-rotation engine
  in four models, Green-Schwarz exact.*
* R6472 (numerical): *Sample of 36000 at levels (2, 2, 10/3) with integral charges: outside SU(5) complete families are 0, 2, 4, 6, 8,
  12, never three.*
* R6473 (numerical): *Three N = 1 tachyon-free models with exactly three net families and no SM-charged vector outside the SM
  group, two with k = (2, 2, 10/3); vector-like fractional charges.*
* R6474 (numerical): *One-loop couplings of R6473: miss 3.6 in 1/alpha without extra matter at k_Y = 10/3, exact with one free mass per
  type.*
* R6475 (symbolic): *Even self-dual (22,6) lattice with right part A2^3 where Z6-I and (1/3, -1/3, 0) commute.*

## Siguiente paso

Orden de los acoplos de masa de los pares en B fila 10 y A fila 6: ver si algún vacío plano da masa a todos los
fraccionarios y deja los tipos en la jerarquía que piden las fuerzas. Después, contar modelos en la red con A₂³.

## Reproducir

`PYTHONPATH=src;agents/opus-5.5-high/scripts` y, para la hipercarga, `e6_z6i_levels.py` y `e6_z6i_levels_y.py` de la rama
`opus-5.5-high/local-z6i-levels` (50b8a024). Orden: `z3xz6_right`, `z3xz6_levels CASO 1000 1 LOG`,
`z3xz6_hypercharge LOG SALIDA`, `z3xz6_hit SALIDA LÍNEA` (A: 3 y 18; B: 4), `z3xz6_forces`. Menos de 7 minutos y 300 MB cada uno.

---

# Criterio de aceptación, escrito antes de calcular

Tarea `z3xz6`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Partida: `local-quotient-three` fb6c8c28.

## Criterio de aceptación (escrito antes de calcular)

θ es el giro de orden 6, φ el elemento extra de orden 3, h y s sus desplazamientos a la izquierda.

1. **Lista de φ.** Todos los elementos de orden 3 de W(E₆) que conmutan con el giro derecho y dejan N ≥ 1 para el grupo
   entero. Enumeración completa de los 51 840 elementos, polinomios característicos exactos y carga supersimétrica
   exacta (no solo ángulos). Lo mismo con Z6-II. Si la lista sale vacía hace falta además una demostración y un control
   positivo: una red donde el mismo programa sí encuentre φ.
2. **Izquierda.** Decir qué φ_L son posibles, con el ajuste de niveles de cada sector, 6 h·s entero y torsión discreta.
3. **Índice** del cociente por representación, con las constantes de los sectores nuevos fijadas por consistencia, no por
   ajuste a tres familias. Prueba: índice entero y relación de Green–Schwarz exacta en todas las cargas.
4. **Un acierto exige todo esto a la vez:**
   * tres familias netas (Q, uᶜ, dᶜ, L, eᶜ) = (3, 3, 3, 3, 3) y ningún exótico neto;
   * **grupo del Modelo Estándar**: SU(3) × SU(2) × U(1)_Y fuera de todo SU(5) sin romper, contando todos los vectores sin
     masa, también los de sectores torcidos en reposo a la derecha y los neutros bajo el Cartan; o bien un grupo mayor
     que campos presentes en el modelo puedan romper hasta ahí;
   * anomalías y Green–Schwarz, cero taquiones, N dicho;
   * dos métodos.
   Si falta uno, no es un acierto, y se dice cuál falta.
5. **Orden:** se para en el primer paso que cierre la pregunta. Si el paso 1 cierra el giro Z6-I, la única extensión que
   admito es la otra lectura de «Z₃ × Z₆»: θ de orden 6 a la izquierda y de orden 3 a la derecha (el giro Z3 de R6328),
   donde φ también rota la derecha.
6. **Modelos explícitos** solo por el índice y con regla fija de antemano: desplazamientos h, s al azar con semilla fija, o los
   ya guardados. Una muestra se llama muestra. Si hay acierto, lo siguiente son las fuerzas a un lazo.
