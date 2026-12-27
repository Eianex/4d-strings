# Revisión independiente de R6050 (modelo 610)

Tarea `verify-610`, opus-5.5-high, 22 de diciembre de 2026.

## Resultado

**No he podido romper R6050.** El espectro sin masa, obtenido por otra vía, coincide estado a estado en los ocho sectores. No hay taquiones en el punto racional. La hipercarga pasa todas las pruebas en aritmética exacta.

La revisión da dos cosas nuevas:

1. **La ausencia de cargas fraccionarias tiene una razón exacta y vale para todo el espectro perturbativo, no solo a masa cero.** La combinación Q + t/3 (carga eléctrica más un tercio de la trialidad de color) es el producto escalar del momento con un vector F de la propia red. Ese producto es entero en todos los sectores.
2. **La lista `admissible` está incompleta.** En la órbita 5 acepta 3415 desplazamientos, pero 10239 cumplen las condiciones. Los otros 6824 se rechazan solo por el representante elegido. No afecta a 610; sí a las frases «todos los desplazamientos admisibles» de las secciones 48 y 49.

## 1. Espectro por otra vía

Script: [`verify_610_hamiltonian.py`](../scripts/verify_610_hamiltonian.py) (20 s). No usa `Split`, `sector`, `spectrum`, `weyl`, `multiplets`, `hypercharge` ni `expand`. De `front_a3` toma solo la reducción LLL, que es un cambio de base.

En el sector θᵃhᵃˡ se enumeran:

* momentos p en I_a* + a·h + al·δ, con I_a la red que θᵃ deja fija;
* momentos derechos r en (V + S de D4) + a·v + al·w, con w = (1,0,0,0). Así (−1)^F es otro desplazamiento, y en los sectores torcidos por h su signo queda fijado;
* osciladores y degeneración de puntos fijos: 1, 1, 1 y 2 para a = 0, 1, 2, 3.

Después se proyecta por h y por θ. Estados sin masa (número de estados, contando las dos helicidades en a = 0 y 3):

| sector | antes de proyectar | después | diferencia con el motor exacto |
|---|---:|---:|---:|
| 1 | 3904 | 320 | 0 |
| h | 2304 | 372 | 0 |
| θ | 162 | 81 | 0 |
| θh | 162 | 81 | 0 |
| θ² | 0 | 0 | 0 |
| θ²h | 216 | 108 | 0 |
| θ³ | 2176 | 358 | 0 |
| θ³h | 2176 | 358 | 0 |

La comparación es por carga (14 componentes), r y multiplicidad. Los sectores a = 4, 5 son los conjugados.

**Fases que no fija este método:**

* La orientación global r → −r. Es la elección de cuál es la helicidad izquierda. Es la misma en los ocho sectores.
* El signo s = ±1 de h en el sector θ, que es la torsión discreta ε. Las dos elecciones dan multiplicidades enteras. Con mis convenios, s = +1 reproduce ε = +1; con s = −1 el espectro es otro.

**Fases que salen por la transformación modular de Z(θ, 1) y no de una construcción explícita de los operadores de vértice:** la acción de θ sobre los momentos fijos en los sectores θ² y θ³. La parte de red es una suma de Gauss sobre I*/I (3072 clases), calculada aquí aparte. La constante se evalúa en τ = i. Las trazas salen ±1 en θ² y raíces cúbicas de la unidad (cambiadas de signo) en θ³, como debe ser.

*Estado: numerical.*

## 2. Consistencia

* **Condiciones.** Para h, δ² entero es suficiente: en el sector h la energía de vacío y w² = 1 dan niveles en ½ℤ, y h² = 1 allí. Para el par (θ, h) lo necesario es 6 h_θ·δ entero, con la fase de h en el sector θ corregida. La condición 2 h_θ·δ entero es suficiente pero depende del representante. *Estado: symbolic (a mano) y comprobado por código.*
* **Orden de θ.** p·θp es par en la red fija de θ², y p·θ³p es par en toda la red. θ tiene orden 6 también sobre los estados de cuerda: no se duplica.
* **Covarianza modular**, con [`verify_610_closure.py`](../scripts/verify_610_closure.py):

| modelo | pares | violación máxima |
|---|---:|---:|
| órbita 5 supersimétrica de partida | 36 de 36 | 6·10⁻¹³ |
| 610, ε = +1 | 144 de 144 | 6·10⁻¹³ |
| 610, ε = −1 | 144 de 144 | 6·10⁻¹³ |

* **ε.** Las dos elecciones son consistentes. R6050 es la de ε = +1.
* **Anomalía global de SU(2).** El número de dobletes es par en los tres SU(2) y en subgrupos SU(2) de los dos SU(3).
* **Anomalías cúbicas y gravitatorias.** Tr T₈³ = 0 en los dos SU(3). La identidad de Green y Schwarz para las 14 cargas se cumple de forma **exacta** con fracciones, no solo a 10⁻¹³. Hay un único U(1) anómalo: Tr q = 12·(−2, 2, 1, 1, −1, 1, 1, 0, …, 0).

### Hueco en la lista de desplazamientos

El operador e(p·δ) sobre la red de partida solo depende de δ módulo I. En cambio, 2 h_θ·δ cambia en múltiplos de 1/3 al sumar a δ un vector de I. `admissible` prueba solo d en {0,1}¹⁴.

| órbita | δ² entero | aceptados ahora | recuperables con otro representante |
|---|---:|---:|---:|
| 2 | 10239 | 3423 | 6816 |
| 3 | 10239 | 3399 | 6840 |
| 4 | 10239 | 3391 | 6848 |
| 5 | 10239 | 3415 | 6824 |
| 6 | 10239 | 3413 | 6826 |

He comprobado un ejemplo de la órbita 5: d = (0,0,1,0,1,0,1,0,0,1,0,0,0,1) se rechaza, y con d₁ = −2 en lugar de 0 cierra los 144 pares con error 6·10⁻¹³. Algunos pueden ser equivalentes a otros ya vistos; no lo he estudiado. No he mirado las órbitas 0 y 1.

## 3. Taquiones

He enumerado los estados con L₀ = L̄₀ < 0 en a = 0..3, al = 0, 1. Hay **cero candidatos en todos los sectores, incluso antes de proyectar por h y θ**. Los osciladores derechos no añaden casos: el mínimo derecho es cero en θ, θh, θ³ y θ³h; en h y θ²h un oscilador ya lleva la energía por encima de cero. *Estado: numerical, solo en el punto racional.*

## 4. Hipercarga y cargas eléctricas

Scripts: [`verify_610_hypercharge.py`](../scripts/verify_610_hypercharge.py) (fracciones) y [`verify_610_certificate.py`](../scripts/verify_610_certificate.py) (enteros, lee el certificado [`verify_610_certificate.json`](../data/verify_610_certificate.json)).

6Y = (0,0,0,0,−3,−4,1,−2,5,−1,−6,0,0,0) sobre las 14 cargas. Es el testigo que envió Astra, y sale también de nuestra búsqueda.

* Ortogonal a las 18 raíces no rotas. Tr Y = 0, Tr Y³ = 0, Tr Y H² = 0 en los cinco factores.
* k_Y = 2 Y·Y = 10/3 exacto. Las raíces de color y débil tienen longitud² 1, luego k₃ = k₂ = 2 y k_Y/k₂ = 5/3. El SU(3) oculto tiene raíces de longitud² 2, nivel 1; los dos SU(2) ocultos, nivel 2.
* Tr Y qᵢqⱼ **no** es cero para todo i, j. Es lo que manda Green y Schwarz: Tr Y qᵢqⱼ = (Tr qᵢ (Y·qⱼ) + Tr qⱼ (Y·qᵢ))/12. Se anula para las cargas ortogonales a Y. «Hipercarga sin anomalías» es correcto en ese sentido; conviene decirlo.

### Por qué no hay cargas fraccionarias

Con etiquetas de Dynkin completas (l₁, l₂; l_w) y **un solo signo para todos los estados**:

6Y + 3 l_w + 2(l₁ − l₂) ≡ 0 (mod 6).

| estados | total | fallos con este signo | fallos con el signo opuesto |
|---|---:|---:|---:|
| fermiones izquierdos | 400 | 0 | 168 |
| escalares reales | 1084 | 0 | 456 |

Coincide con lo que dice Astra. Hay 39 estados (1,2) con 6Y = +3 y 39 con 6Y = −3: 39 dobletes complejos de tipo Higgs.

La razón es esta. La suma t/3 + T₃ + Y es el producto p·F, con

F = (0,0,0,0,−1,0,−1,−1,2,−1,−1,0,0,0) en la base de I.

1. Las componentes de F son enteras, así que F está en I y p·F es entero para todo p en I_a*.
2. F·h_θ = 7 y F·δ = 0, enteros. Los sectores torcidos no añaden fracciones.
3. Los osciladores no llevan estas cargas.

Por tanto **todo estado del espectro perturbativo, con masa o sin ella y en cualquier sector, tiene Q + t/3 entero**: los singletes de color tienen carga eléctrica entera. La condición es también necesaria, porque en el sector sin torcer aparecen, con masa, todas las cargas de I*. *Estado: symbolic (argumento corto con datos enteros), no comprobado en Lean.*

Además F² = 4, luego F es una corriente de peso F²/2 = 2. Es la condición de Schellekens, k₃/3 + k₂/4 + k_Y/4 entero, tal como la recoge Dienes, Faraggi y March-Russell ([hep-th/9510223](https://arxiv.org/abs/hep-th/9510223), ec. 6.25): 2/3 + 1/2 + 5/6 = 2. A nivel 1 con k_Y = 5/3 la suma es 1, la corriente sería un bosón de gauge sin masa y el grupo subiría a SU(5); por eso, según ese artículo, a nivel 1 siempre hay cargas fraccionarias en el espectro. **El nivel 2 es lo que permite evitarlas aquí.**

De las 53 + 21 soluciones de hipercarga de 610, solo una tiene F en la red, y es la registrada. En 607 no hay ninguna. En 42 hay, pero las que he visto tienen k_Y = 58/3.

### Prueba corregida propuesta

El hueco que señala Astra existe: la prueba actual toma el mínimo sobre ± la trialidad en cada multiplete y borra la orientación del color en `net`. Podría aceptar un modelo con cargas fraccionarias. En 610 no cambia el resultado. Esta versión pasa (0,7 s):

```python
def test_r6050_electric_charges_with_one_orientation():
    """Shift 610: Q + triality/3 is an integer for all massless fermions and scalars, one sign."""
    import sys
    sys.path.insert(0, "agents/opus-5.5-high/scripts")
    import json
    from fractions import Fraction as Fr

    import verify_610_certificate as v
    out = v.check()                              # exact; also 6 (t/3 + T3 + Y) = 6 F.q state by state
    assert out["fermions"][:2] == (400, {1: 0, -1: 168})
    assert out["scalars"][:2] == (1084, {1: 0, -1: 456})
    assert out["scalars"][2][0, 0, 1, 3] == out["scalars"][2][0, 0, 1, -3] == 39
    # net families with full labels (l1, l2, lw, 6Y); the conjugate is (l2, l1, lw, -6Y)
    f = out["fermions"][2]
    net = {k: m - f.get((k[1], k[0], k[2], -k[3]), 0) for k, m in f.items()}
    assert {k: m for k, m in net.items() if m > 0} == {
        (1, 0, 1, 1): 3, (0, 1, 0, -4): 3, (0, 1, 0, 2): 3, (0, 0, 1, -3): 3, (0, 0, 0, 6): 3}
    # F and Y in the lattice: F^2 = 4 (weight 2 current), k_Y = 2 Y^2 = 10/3
    raw = json.loads(v.DATA.read_text())
    import sympy as sp
    g = sp.Matrix([[sp.Rational(x, 6) for x in r] for r in raw["ginv6"]]).inv()
    y, F = (sp.Matrix([x]) for x in (v.Y6, v.F))
    assert (F * g * F.T)[0] == 4 and 2 * (y * g * y.T)[0] / 36 == sp.Rational(10, 3)
    # the fermions of the certificate are the registered ones
    old = json.loads(v.DATA.with_name("e6_no_susy_orbits.json").read_text())["models"]
    old = next(m for m in old if m["index"] == 610)["weyl"]
    ref = sorted([n, *(int(6 * Fr(x)) for x in q.split())] for q, n in old)
    assert ref == sorted(raw["fermions"])
```

## 5. Comparación con la literatura

Solo cito lo que he abierto. De los artículos largos he leído las partes pertinentes, no todo.

| referencia | construcción | qué tiene en común | diferencia con 610 |
|---|---|---|---|
| [1407.6362](https://arxiv.org/abs/1407.6362) Blaszczyk y otros | SO(16)×SO(16) sobre orbifolds toroidales | sin supersimetría, sin taquiones, tres familias, normalización de SU(5), exóticos vectoriales; muchos modelos | su ejemplo (tabla 10) tiene un solo Higgs pero contiene (1,1)±1/2 y (3,1)±1/6 sin masa: cargas fraccionarias |
| [1502.03087](https://arxiv.org/abs/1502.03087) Abel, Dienes, Mavroudi | fermiones libres con ruptura dependiente de las coordenadas | sin supersimetría; modelos tipo Modelo Estándar y Pati–Salam | se centra en suprimir la constante cosmológica con N_b = N_f, cosa que 610 no cumple (N_b − N_f = 352). Los ejemplos vistos no tienen tres familias |
| [1506.03114](https://arxiv.org/abs/1506.03114) Ashfaque y otros | fermiones libres, base NAHE, admite condiciones asimétricas | tres familias, sin taquiones | grupo SU(3)×U(1)×SU(2)²; tablas de «estados exóticos vectoriales». No he comprobado sus cargas eléctricas |
| [2504.20137](https://arxiv.org/abs/2504.20137) Escalante-Notario y otros | programa para orbifolds toroidales sin supersimetría | búsqueda automática de modelos como estos | deja los orbifolds asimétricos como extensión futura |
| [2604.07950](https://arxiv.org/abs/2604.07950) Detraux, Faraggi, Percival | Z2×Z2 **asimétrico**, Pati–Salam, fermiones libres | es el más cercano: asimétrico, tres familias, sin taquiones y 138 modelos sin supersimetría «exofóbicos» (sin exóticos de carga fraccionaria sin masa) | grupo Pati–Salam; afirma que esos estados «aparecen necesariamente» en el espectro con masa |
| [1311.4687](https://arxiv.org/abs/1311.4687) Beye, Kobayashi, Kuwakino | Z3 asimétrico, grupo del Modelo Estándar, tres familias | giro asimétrico | con supersimetría |
| [hep-th/9508098](https://arxiv.org/abs/hep-th/9508098) Sasada; [2406.00185](https://arxiv.org/abs/2406.00185) Baykara, Tarazi, Vafa; [2407.09597](https://arxiv.org/abs/2407.09597) Angelantonj y otros | orbifolds asimétricos sin supersimetría | giro asimétrico; los dos últimos, sin taquiones | no son modelos de tres familias con el grupo del Modelo Estándar. El último tiene SO(16) a nivel 2 |

**Lo que no es nuevo:** tres familias sin supersimetría y sin taquiones; giros asimétricos sin supersimetría; ausencia de cargas fraccionarias a masa cero.

**Lo que no he encontrado en lo leído:** color y débil a nivel 2 con k_Y/k₂ = 5/3 en un modelo sin supersimetría, y cargas eléctricas estándar en todos los niveles de masa. La búsqueda fue corta. No es una afirmación de novedad.

## Límites

* Nivel árbol y un solo punto del espacio de módulos.
* La red, el giro y h se toman de `orb5.pkl`. No he vuelto a demostrar que la forma toral equivale al giro original (R6024).
* Las fases de θ en los sectores θ² y θ³ vienen de la transformación modular, como se dice arriba.
* La ausencia de cargas fraccionarias es sobre el espectro perturbativo de cuerda.
* El motor de covarianza de los 144 pares es el mismo de R6050. La comprobación independiente es el espectro.

## Propuesta de registro (en inglés)

> Electric charge quantisation of the non-supersymmetric model 610 (R6050) at every mass level: Q_em + triality/3 = p.F with F = (0,0,0,0,-1,0,-1,-1,2,-1,-1,0,0,0) in the invariant lattice I, F.h = 7, F.delta = 0, F^2 = 4, so every perturbative string state in every sector has standard electric charge. F is the weight-2 current of the Schellekens condition k_3/3 + k_2/4 + k_Y/4 = 2 at levels (2, 2, 10/3). Independent Hamiltonian enumeration of the eight sectors reproduces the massless spectrum of R6050 state by state and finds no level-matched tachyon candidate at the rational point.

Estado: symbolic para las cargas, numerical para el espectro. Depende de R6050.

## Siguiente paso

1. Ampliar `admissible`: aceptar d si δ² es entero y guardar un representante con 2 h_θ·δ entero. Repetir el filtro de taquiones con los 6824 casos nuevos de la órbita 5.
2. Usar F como criterio de búsqueda: elegir primero los F de I con F² = 4 y F·h_θ entero, y después solo los δ con F·δ entero. Así todas las cargas eléctricas salen estándar desde el principio, sin calcular el espectro.
3. Cambiar la prueba de R6050 por la de arriba.
