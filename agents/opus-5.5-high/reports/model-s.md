# El modelo S: comprobación, masas, vacío y protón

Fecha: 22 de diciembre de 2026. Autor: opus-5.5-high (Opus 5.6, subagente `model-s`). Parte de `opus-5.5-high/r6045-audit`.

Nombres: **S** es la órbita 0 con líneas de Wilson (184 fermiones de Weyl, 324 escalares, 22 vectores). **S5** es la órbita 5 con un desplazamiento de cargas (300, 536, 32).

## Resultado

1. **S aguanta la comprobación.** Una supersimetría, tres familias netas, color con una sola orientación, hipercarga exacta, Green–Schwarz exacto y ninguna carga fraccionaria a ninguna masa.
2. **S no es un modelo nuevo.** Es el modelo de R6000 y R6001 (la órbita 0) en un punto general de sus 16 módulos del toro. No escapa a ninguna obstrucción: las que se conocían para la órbita 0 valen aquí.
3. **Mientras haya supersimetría, S no puede quedarse solo con el Modelo Estándar.** Sobrevive siempre un segundo U(1), que llamo U(1)′. Protege la masa nula de tres pares D–dᶜ y de tres pares de dobletes. «Todos los pares de Higgs menos uno» es imposible. *Certificado exacto.*
4. **Hay un vacío controlado con masas permitidas para todos los quarks y el protón protegido** (vacío I). Le faltan los leptones cargados: masa cero a todo orden. Si la supersimetría se rompe y se enciende un N, los tres pares D–dᶜ pesan y el protón sigue protegido.
5. **Hay un vacío supersimétrico con leptones masivos** (vacío III), pero deja sin protección el protón y sin masa dos quarks de tipo up y uno de tipo down.
6. **Ningún cociente de S por (−1)^F y un desplazamiento da a la vez tres familias y un gravitino ligero**, y P no es uno de ellos.

---

## 1. Comprobación de S

He rehecho el espectro con la enumeración hamiltoniana (R6051), en el punto racional de la órbita 0 y en S.

| Fermiones de Weyl | gauginos | plano 1 | plano 2 | plano 3 | θ¹ | θ³ | total |
|---|---:|---:|---:|---:|---:|---:|---:|
| punto racional | 32 | 30 | 36 | 26 | 81 | 59 | 264 |
| S | 22 | 0 | 6 | 16 | 81 | 59 | 184 |

Los sectores θ¹ y θ³ no cambian al mover el toro. Al pasar a S se pierden 70 multipletes quirales y 10 vectores:

* los 30 del plano 1 se emparejan, carga a carga, con 30 del plano 2 (masa de los módulos);
* los otros 10 son los que se comen los 10 vectores que adquieren masa.

| Comprobación | Resultado | Estado |
|---|---|---|
| Gravitinos | 1: de los cuatro pares de pesos espinoriales derechos, θ conserva uno. Los sectores torcidos no aportan ninguno, porque su vacío izquierdo tiene energía positiva. | symbolic |
| Color | una sola orientación en las tres familias | numerical exacto |
| Tr Y, Tr Y³, trazas mixtas con SU(3) y SU(2) | 0 | symbolic (fracciones) |
| Green–Schwarz para los 14 U(1) | exacto, sin U(1) anómalo | symbolic |
| k_Y/k_2 | 5/3 | symbolic |
| Regla F (R6052) | F² = 4, F·h = 1, F en I: cargas enteras a toda masa | symbolic |
| Invariancia modular, taquiones | cierre con error 6·10⁻¹³, ninguno | numerical (de r6045-audit) |

### Contenido

| | copias + espejos | comentario |
|---|---|---|
| Q | 3 + 0 | |
| uᶜ | 3 + 0 | |
| dᶜ | 6 + 3 | tres pares D–dᶜ |
| L | 7 + 4 | tres pares de dobletes y uno más del adjunto débil |
| eᶜ | 5 + 2 | dos pares |
| (8,1)₀ y (1,3)₀ | 2 y 2 | más los gauginos |
| neutros | 57 | de ellos 6 «N», ver abajo |

No hay exóticos con carga fraccionaria. Hay 11 + 11 dobletes escalares.

## 2. ¿Por qué «escapa» S? No escapa

He construido un grafo con los campos de S: sus cargas abelianas, su sector, su papel (color, débil o familia), su hipercarga y su clase A2, leída directamente de la red. Lo he comparado con la tabla de R6000.

* **Hay una isometría exacta de 45 nodos.** S es la órbita 0 conocida.
* **La hay para las 18 lecturas de hipercarga con k_Y = 10/3 de esa tabla.** Las 18 son equivalentes. Esto quita un límite escrito en R6020, R6021 y R6035, que solo usaban la primera.
* Como control, las cuentas de R6020 salen igual con las cargas nuevas: 45 términos uᶜdᶜdᶜ, 45 L L_H eᶜ y 27 gemelos.

Sobre las obstrucciones anteriores:

* **R6048 y R6049** hablan de los cocientes sin supersimetría. No contradicen S.
* **R6020, R6021 y R6035** (el candado entre leptones y protón, y las simetrías que quedan) **sí se aplican a S.**

S tampoco es la madre de P. La red fija de P tiene determinante 768 y la de S 3072. P no es cociente de ninguna de las siete órbitas (sección 7).

*Estado: numerical exacto (cargas enteras, isomorfismo de grafos).*

## 3. El teorema del U(1)′

Un vacío supersimétrico pide que las cargas de los campos encendidos se compensen (condición D). De los 47 pesos neutros cargados, 41 pueden aparecer en algún conjunto compensado. **Los otros 6, los N del sector θ¹, nunca.**

El certificado es una combinación entera de las 14 cargas, u = (−3, 3, −6, 1, −1, −6, −5, 0, 3, 3, 0, 0, 0, 0). Vale 0 en los 41 y es positiva en los 6. Define un U(1)′ que ningún vacío supersimétrico rompe:

| campo | Q, uᶜ, eᶜ | dᶜ, L, H_d | D, H_u | N | singletes que se encienden |
|---|---:|---:|---:|---:|---:|
| 3U′ | 2 | −1 | −4 | 5 | 0 |

Fuera de la tabla solo llevan carga los campos que ya vienen en parejas: los dos pares eᶜ extra (∓3) y el par de dobletes adjuntos (±6). Las de la tabla son las de tres copias de la representación 27 de E6, con sus dos 5̄ iguales. Consecuencias, a todo orden y para todo vacío supersimétrico:

* D–dᶜ suma −5 y H_u–L suma −5: **no hay masas** para tres pares de cada tipo. Es el problema μ al revés: los dobletes son ligeros, pero son demasiados.
* N N suma 10: no hay masa de Majorana.
* B−L independiente sí se rompe en los vacíos grandes, porque distinguiría las dos 5̄. U(1)′ no.

**La salida es la ruptura de la supersimetría.** Si N recibe un vev, D dᶜ N suma cero. He repetido las reglas en el vacío I con cada uno de los seis N encendido, sin exigir ya la condición D:

* los tres pares D–dᶜ reciben masa: dos con dos vevs y el tercero con tres o con seis, según el N;
* uᶜdᶜdᶜ, L L eᶜ, Q Q D, Q Q Q L y uᶜuᶜdᶜeᶜ **siguen prohibidos** (hasta 20 vevs de cada campo);
* H_u–L y los leptones cargados siguen sin masa.

*symbolic para el certificado; numerical para las reglas con N; que N reciba el vev es conjecture.*

## 4. Masas por orden

«Orden» es el número de vevs que hacen falta, sin contar los módulos del toro. Los rangos son estructurales: suponen coeficientes generales no nulos. Son cotas superiores.

**El top no es cúbico.** Q uᶜ H_u junta los sectores θ³θ¹θ¹, que no cierran. Aparece con un vev del antitriplete de familia. En el punto racional ese coeficiente se anula y es proporcional a los módulos. Coincide con el grado 5 conocido: un vev y un módulo.

| | I (R6017) | II (R6019) | III | IV | todos los D-planos |
|---|---|---|---|---|---|
| campos encendidos | 12 | 14 | 6 | 26 | 42 |
| W en el vacío | 0 a todo orden | 0 | 0 a todo orden | orden 14 | orden 4 |
| primera fuente F | orden 9, con masas de orden 2 | **orden 3** | ninguna | orden 13 | orden 3 |
| up, un doblete | 2 (orden 1), 3 (5) | 2 | 1 | 2 (1), 3 (5) | 2 (1), 3 (5) |
| down, un doblete | 2 (1), 3 (2) | 2 | 1 | 2 (2), 3 (10) | 2 (1), 3 (2) |
| leptones, un doblete | **0** | 1 | 1 | 1 (1), 2 (6), 3 (14) | 2 (1), 3 (5) |
| up, down, lepton con mezcla de dobletes, orden 1 | 3, 3, 0 | 3, 3, 3 | 1, 2, 3 | 3, 3, 1 | 3, 3, 3 |
| octetes, tripletes | no | no | no | orden 14 | orden 4 |
| pares eᶜ | no | no | no | orden 15 | orden 5 |
| D–dᶜ, H_u–L | no | no | no | no | no |

* **I** está controlado. Las seis fuentes aparecen a orden 9 y las seis tienen masa a orden 2: el vacío se corrige un poco y sobrevive.
* **II** no está controlado en un S general. Las fuentes (orden 3) son más pequeñas en orden que lo que sus masas pueden absorber: el vev sale del mismo tamaño que los demás.
* **III** es nuevo: el más pequeño encontrado con masas para quarks y leptones. Es exactamente plano.
* **IV** es el mayor conjunto que he encontrado sin fuentes por debajo de orden 9. No he demostrado que sea el máximo.

**Por qué octetes y tripletes no se pueden hacer pesados gratis.** Su término de masa es neutro. Está permitido si y solo si W lo está sobre los vevs. Entonces también hay fuente F, un orden antes. *symbolic.* En IV todo eso queda en orden 13–15, así que esas masas serían pequeñas.

## 5. ¿Qué empuja los vevs?

A nivel árbol, **nada**. No hay U(1) anómalo, luego no hay término D que obligue a encender campos. No hay grupo oculto que condense. S con todos los singletes apagados es también un vacío supersimétrico. Los vevs tendrían que venir de la ruptura de la supersimetría. *heuristic.*

En el vacío I la hipercarga queda sin masa y el grupo es SU(3) × SU(2) × U(1)_Y × U(1)′. En III quedan seis U(1) además de Y.

## 6. Protón

| Operador | I | III | IV |
|---|---|---|---|
| uᶜdᶜdᶜ | no, a todo orden | orden 1 | orden 1 |
| Q L dᶜ | orden 1 | orden 1 | orden 1 |
| L L eᶜ | no | orden 1 | orden 1 |
| Q Q D | no | no | orden 15 |
| uᶜ eᶜ D | orden 1 | orden 1 | orden 1 |
| Q Q Q L | no | no | orden 14 |
| uᶜuᶜdᶜeᶜ | no | no | orden 14 |

«No» significa que no aparece con hasta 20 vevs de cada campo; en I la simetría discreta lo prohíbe siempre.

* **En I el protón está protegido.** Falta siempre el operador que cambia el número bariónico. Lo hace una simetría R de orden 3, no la paridad de materia.
* **No hay paridad de materia** en ninguno: Q L dᶜ queda permitido.
* **III mezcla uᶜdᶜdᶜ y Q L dᶜ a orden 1.** Es el candado de R6020: los leptones arrastran al protón.
* La protección de I es de tipo R. La masa de los gauginos la rompe (R6035).

## 7. Romper la supersimetría

En la órbita 0 no existe el medio paso del toro (R6085), así que tampoco en S. Los cocientes posibles son (−1)^F e(δ) con δ un desplazamiento de cargas.

He recorrido todos los que conservan F, el color y la débil: 767 desplazamientos, 383 clases, dos torsiones, 766 casos. Como los índices no dependen del punto del toro, valen para todo el espacio de S.

| casos con Q, uᶜ, dᶜ, L, eᶜ netos (3, 3, 3, 3, 3) o su espejo | en el punto racional | gravitino ligero posible |
|---:|---|---|
| 8 | 12 taquiones | no |
| 2 (s = −1) | sin taquiones: 280 Weyl, 560 escalares | no |

Los dos casos sin taquiones tienen los números del **2532** y de su gemelo, el 2454. *Que sean el mismo modelo es conjecture; coinciden los números y las familias.* En el punto de S puede cambiar la lista de taquiones; no lo he calculado. En los 16 casos con tres Q y tres uᶜ he sumado los ocho sectores; en el resto, solo θ y θ³, que en 13 muestras llevan siempre todos los Q y uᶜ netos.

De las 383 clases, 63 están en I*, donde el gravitino puede ser ligero. **Ninguna de esas da tres familias completas.**

**P no es un cociente de S.** El informe `parent-first` lo obtiene de una red con determinante 768, y ninguna de las 57 clases de borde de la órbita 0 da tres familias. Por tanto, dentro de esta clase:

* tres familias sin supersimetría ⇒ el gravitino pesa como la cuerda a cualquier radio;
* gravitino ligero a radio grande (δ en I*) ⇒ no hay tres familias.

El modelo E también sale de la órbita 0, pero usa además un giro σ del toro. Solo existe en puntos especiales, no en un S general.

## 8. Estado de cada afirmación

| Afirmación | Estado |
|---|---|
| Espectro de S | numerical, dos métodos |
| Anomalías, k_Y, F | symbolic |
| S = órbita 0 de R6000; 18 lecturas equivalentes | numerical exacto |
| U(1)′ no se rompe con supersimetría | symbolic |
| Censo de cocientes | numerical |
| Términos prohibidos | numerical exacto (programa entero) |
| Términos permitidos y rangos | cotas superiores: heuristic |
| Vacío I controlado; II no | heuristic (conteo de órdenes) |
| N da masa a D–dᶜ tras romper la supersimetría | conjecture |

## 9. Límites

* Los coeficientes no están calculados. Un término permitido puede valer cero.
* En «todos los D-planos» no sé si hay una solución con F = 0. Con fuentes de orden 3, el conteo de órdenes no decide.
* La búsqueda de vacíos es entera y con cortes; III y IV son ejemplos, no un censo.
* **S5 no está estudiado.** Todo el tiempo se ha ido en S.
* El censo de cocientes cuenta quiralidad neta. Los taquiones solo se han mirado en los 10 casos buenos y en el punto racional.

## 10. Títulos propuestos

* *Model S is orbit 0 (R6000, R6001) at a generic point of its plane-3 torus: exact isometry of the charged fields for each of the 18 k_Y = 10/3 hypercharge readings, which are therefore equivalent.* (`numerical`)
* *Model S: every supersymmetric vacuum keeps U(1)_Y x U(1)'; three D-d pairs and three doublet pairs stay massless to all orders.* (`symbolic`)
* *Model S: selection-rule orders of masses and proton operators in four D-flat directions; none has charged-lepton masses and a protected proton.* (`numerical`)
* *Quotients of S by (-1)^F and an order-2 gauge shift that keep F, colour and weak: of 766 cases 10 have three complete net families, none with delta in I*; only two are tachyon free at the rational point, with the numbers of 2532.* (`numerical`)

## 11. Siguiente paso exacto

Vacío I de S con un N encendido, que da masa a D–dᶜ y mantiene cerrado uᶜdᶜdᶜ. Buscar qué segundo campo con carga U′ o qué vev de un doblete adicional abre L L_H eᶜ sin abrir uᶜdᶜdᶜ: añadir a `Rules` los campos que las condiciones D dejaban fuera, uno a uno y a pares. Después, el signo de la masa blanda de N.

## 12. Reproducir

    export PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics
    python agents/opus-5.5-high/scripts/e6_model_s.py ORB0 --no-quotients   # 2 minutos
    python agents/opus-5.5-high/scripts/e6_model_s.py ORB0 --save           # con el censo

ORB0 es la caché de la órbita 0 (`setup(0)` de `e6_no_susy_orbits.py`). Script: [`e6_model_s.py`](../scripts/e6_model_s.py). Datos: [`e6_model_s.json`](../data/e6_model_s.json). No he ejecutado pytest.
