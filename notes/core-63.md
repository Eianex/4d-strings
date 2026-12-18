# R980–R987 · E8 × E8 dentro del marco 6A: ¿hay un modelo de tres familias?

Registros R980–R987 (hilo del issue #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo
usamos los primos 2 y 3. Código: [`src/strings4d/core_sixtythree.py`](../src/strings4d/core_sixtythree.py);
scripts: [`scripts/core63_lifts.py`](../scripts/core63_lifts.py) (tabla de elevaciones de Weyl),
[`scripts/core63_scan.py`](../scripts/core63_scan.py) y
[`scripts/core63_complete.py`](../scripts/core63_complete.py) (barrido de líneas de Wilson),
[`scripts/core63_flipped.py`](../scripts/core63_flipped.py) (SU(5) invertido),
[`scripts/core63_recheck57.py`](../scripts/core63_recheck57.py) (revisión de core-57) y
[`scripts/core63_pack.py`](../scripts/core63_pack.py); datos: `tests/data/core63_lifts.json` y
`tests/data/core63_scan.json`; pruebas rápidas (unos 15 s):
[`tests/test_core_sixtythree.py`](../tests/test_core_sixtythree.py). Continúa
[core-56.md](core-56.md) (R910–R915), [core-57.md](core-57.md) (R920–R925) y
[core-60.md](core-60.md) (R950–R956).

## Respuesta corta

**¿Se había evaluado E8 × E8 dentro del marco 6A?** Solo en parte. Los puntos E8 × E8 de
core-26 a core-45 son orbifolds **de red** (asimétricos) construidos con el giro 6A, así que sí
están dentro del marco, pero solo cubren un censo acotado de puntos racionales. El cierre de
core-46 (R813) y de core-60 (R956) habla de SU(5) de nivel 2 y de los puntos 5/3 de ese censo.
Lo que **nunca** se había hecho es lo de core-56 para E8 × E8: clasificar los **orbifolds
simétricos** Z6-II de E8 × E8 (desplazamiento V más líneas de Wilson) según la forma 6A, P1 y la
cota de energías. Esta nota lo hace.

**Veredicto (R987): no hay ningún modelo E8 × E8 de tres familias del Modelo Estándar dentro del
marco 6A** en la construcción barrida (T⁶ = red SU(3)³, todas las líneas de Wilson discretas).
Pero el resultado es distinto del de Spin(32)/Z2 y la condición que lo mata es otra:

1. **Clasificación** (R980–R982, *comprobado por código, exacto salvo la saturación indicada*).
   Hay **61 clases** Z6-II de E8 × E8 (pares de clases de Kac con invariancia modular). 33
   cumplen la cota de energías de 6A y 20 cumplen P1. **14 son marcos 6A** (12 ya en módulos
   genéricos) y **5 son 6A con P1**. De esas 5, **3 tienen energías torcidas exactamente
   (−1/6, −1/3, −1/2)**, como V\* en Spin(32)/Z2. Una de ellas tiene el mismo grupo que V\*:
   SU(7) × SO(14) × U(1)³.
2. **Barrido de líneas de Wilson** (R983, *comprobado por código*). Sobre las 5 clases quedan
   **15 370 modelos** con el giro 6A en los 12 puntos fijos, P1 y la cota de energías. Los
   evaluamos todos, uno a uno, y todos están libres de anomalías.
3. **Tres familias de SU(5)₁ dentro del marco 6A: sí** (R985, *comprobado por código, exacto*).
   Al contrario que en Spin(32)/Z2 (core-57: como mucho 2), aquí hay **592 bloques SU(5)
   de nivel 1 con exactamente 3 familias netas**, sin 15 ni otras representaciones exóticas
   bajo SU(5). **Pero esa SU(5) no se puede romper**: a nivel 1 no hay adjunto sin masa (la misma
   obstrucción de R715, R755 y R923).
4. **Modelo Estándar de nivel 1 (k_Y = 5/3): como mucho 2 familias limpias** (R984, *comprobado
   por código, exacto*). Las líneas de Wilson rompen SU(5) en muchos modelos, pero entonces el
   índice neto de dobletes de quarks Q nunca da 3 familias limpias. Con |índice Q| = 3 siempre
   aparecen exóticos quirales, casi siempre de carga fraccionaria. El mejor resultado son
   **2 familias exactas, sin exóticos y con Y no anómala**.
5. **SU(5) invertido** (*flipped*, SU(5) × U(1)_X, que se rompe con un 10 + 1̄0̄ en lugar del
   adjunto; R986, *búsqueda comprobada por código, no exhaustiva*): en los 531 modelos con tres
   familias de SU(5)₁ salen 903 lecturas invertidas y **ninguna da tres familias limpias**. Hay lecturas con
   k_Y en el presupuesto (4/3, 17/12, 22/15, 5/3…), pero todas con exóticos quirales.
6. **Revisión de core-57** (R986): el detector de Modelo Estándar de core-57 se saltaba la mitad
   de las lecturas (las de signo relativo opuesto entre la parte de color y la débil de Y). Las
   hemos recalculado: el número de lecturas se duplica (48 → 96), pero **el veredicto de core-57
   no cambia** (|índice Q| ≤ 1).

**Qué condición lo mata.** En Spin(32)/Z2 (core-57) lo mataba la **forma 6A en todos los puntos
fijos**: con ella no pasaba de 2 familias. En E8 × E8, el marco 6A **sí** deja 3 familias de
SU(5)₁. Lo que falla es **romper SU(5) hasta el Modelo Estándar con 3 familias**:

* la ruptura por campos necesita un adjunto, que no existe a nivel 1;
* la ruptura geométrica (las propias líneas de Wilson) nunca deja 3 familias limpias;
* la ruptura invertida (10 + 1̄0̄) siempre deja exóticos quirales.

Es la misma pared que en los puntos E8 × E8 asimétricos (R804, R956), ahora dentro del marco 6A
de forma exhaustiva.

| Registro | Contenido | Confianza |
|---|---|---|
| R980 | E8: 27 clases de Kac de orden que divide a 6, separadas por el espectro adjunto. E8 × E8 Z6-II: 61 clases modulares; 33 pasan la cota 6A, 20 cumplen P1 | comprobado por código, exacto |
| R981 | Reencuadre de Weyl en E8 con elevaciones de Tits explícitas en la representación adjunta: 40 clases de W(E8) de orden que divide a 6 (37 formas), todas con elevación; controles de Kac correctos | comprobado por código (saturación del muestreo de clases) |
| R982 | 14 clases 6A (12 genéricas), 5 con P1, 3 con energías exactamente (−1/6, −1/3, −1/2); grupos | comprobado por código |
| R983 | Barrido de líneas de Wilson en las 5 clases: 15 370 modelos 6A en los 12 puntos fijos, todos evaluados y sin anomalías; la cota de energías nunca quita un modelo 6A | comprobado por código, exacto |
| R984 | Modelo Estándar de nivel 1 con Y de tipo SU(5) (k_Y = 5/3): ningún modelo con 3 familias; máximo 2 familias limpias con Y no anómala | comprobado por código |
| R985 | SU(5)₁ con exactamente 3 familias dentro del marco 6A (592 bloques), irrompible a nivel 1 | comprobado por código, exacto |
| R986 | SU(5) invertido: ninguna lectura limpia de 3 familias. Revisión de core-57: lecturas omitidas, veredicto R922 sin cambios | comprobado por código (búsqueda invertida no exhaustiva) |
| R987 | Veredicto: dentro del marco 6A, E8 × E8 da 3 familias de SU(5)₁ pero no el Modelo Estándar con 3 familias; falla la ruptura de SU(5) | argumento físico sobre resultados comprobados por código |

## 1. Lo básico: por qué E8 × E8 es otro problema

**El marco 6A.** El teorema de D = 4 (R134) habla del giro de los 24 bosones izquierdos
transversos: 2 del espacio-tiempo, 6 geométricos y 16 de la red gauge. Pide que, juntos, tengan
la **forma 6A = 1²2²3²6²**. La forma cuenta los autovalores del giro: a₁ autovalores 1, a₂
autovalores −1, a₃ pares de giros de 120° y a₆ pares de giros de 60°. Para 6A,
(a₁, a₂, a₃, a₆) = (8, 4, 4, 2), y 8 + 4 + 2·4 + 2·2 = 24. Con la rotación Z6-II sobre los
bosones geométricos, la parte gauge (16 bosones) debe tener la forma **1²2¹3²6¹** (core-56, R910).

**Un desplazamiento no gira el Cartan, pero se puede «reencuadrar».** El giro gauge de un orbifold
simétrico es un desplazamiento: un estado de momento p adquiere la fase e^{2πi p·V}. Sobre el
Cartan actúa como la identidad (forma 1¹⁶). Pero el mismo elemento del grupo gauge se puede
conjugar a otro que normaliza **otro** Cartan y actúa sobre él con un elemento w del grupo de
Weyl. La pregunta es si alguna de esas formas es la de 6A.

**Lo nuevo en E8 × E8.** En Spin(32)/Z2, core-56 respondió con la representación vectorial de
dimensión 32 (las matrices son permutaciones con signo). E8 no tiene una representación tan
pequeña: la más pequeña es la adjunta, de dimensión 248. Además, el grupo de Weyl W(E8) tiene
clases de conjugación que no viven en el subgrupo SO(16), así que no basta con copiar core-56.

**Una simplificación.** El desplazamiento es un automorfismo **interior** de e8 ⊕ e8, y conjugar
un automorfismo interior da otro interior. El intercambio de los dos E8 es exterior, así que nunca
aparece en un reencuadre. Por tanto **cada E8 se reencuadra por separado**, y la forma gauge es el
producto de dos formas de 8 dimensiones, una por cada E8.

## 2. R980: las clases Z6-II de E8 × E8

**Clases de Kac.** Un elemento de orden que divide a 6 del grupo E8 (que es a la vez simplemente
conexo y adjunto) está determinado, salvo conjugación, por sus **etiquetas de Kac**
(s₀, s₁, …, s₈). Son enteros ≥ 0 con

  s₀ + 2s₁ + 3s₂ + 4s₃ + 6s₄ + 5s₅ + 4s₆ + 3s₇ + 2s₈ = 6.

Los coeficientes 2, 3, 4, 6, 5, 4, 3, 2 son las «marcas» de la raíz más alta de E8 (Kac,
*Infinite dimensional Lie algebras*, cap. 8). El representante es V = Σ sᵢ ωᵢ / 6, donde ωᵢ son
los pesos fundamentales. Ejemplo: s = (2, 2, 0, …, 0) da V = 2ω₁/6 = ω₁/3, un elemento de orden 3.
**Hay 27 clases**, y las 27 tienen espectros distintos en la representación adjunta (cuántos de los
248 estados tienen fase e^{2πi j/6} para cada j). Por eso el espectro adjunto sirve como
**identificador exacto** de la clase.

**El orbifold solo depende del par de clases.** E8 es autodual, así que el módulo torcido es único
y el modelo depende solo de las dos clases de Kac (y del intercambio de los E8). La invariancia
modular es 6(V² − v²) ∈ 2ℤ, con v² = (1 + 4 + 9)/36 = 7/18. Sumar a V un vector λ de la red no la
cambia: 6(2V·λ + λ²) = 12V·λ + 6λ², y 6V·λ ∈ ℤ y λ² ∈ 2ℤ. **Hay 61 clases.**

**Energías torcidas** (la prueba invariante R911). E_L(θ^k) = −1 + δ_k + h(kV), donde
δ_k = ½ Σ η(1 − η) es el desplazamiento de punto cero de la geometría y h(x) = mín ½(P + x)²
sobre la red. Cualquier marco 6A exige E_L ≥ (−1/6, −1/3, −1/2) en θ, θ², θ³, y P1 exige
E_L(θ) = −1/6. **33 clases pasan la cota y 20 cumplen P1** (18 ambas).

## 3. R981–R982: reencuadres de Weyl en E8 y las clases 6A

**Método** (todo exacto salvo la saturación del muestreo):

1. **El álgebra e8 explícita.** Construimos las 248 matrices ad(E_α) con el cociclo de
   Frenkel–Kac, y comprobamos la identidad de Jacobi.
2. **Elevaciones de Tits.** Para la reflexión en una raíz β, n_β = exp(ad e)·exp(−ad f)·exp(ad e)
   (ad e es nilpotente: (ad e)³ = 0). Para w = s_{β₁}⋯s_{β_r}, n_w es el producto.
3. **Todas las elevaciones de orden que divide a 6.** Son n_w·e(b) con b en el subespacio F que w
   deja fijo. Calculamos n_w⁶ = e(c), resolvemos sobre los enteros la condición
   c + 6b ∈ E8 y recorremos todas las b módulo 6·(E8 ∩ F).
4. **Identificar la clase.** Las trazas de (n_w e(b))^k, k = 1, …, 5, dan el espectro adjunto, y el
   espectro dice la clase de Kac.
5. **Las clases de W(E8).** Las muestreamos como potencias de productos de 1 a 8 reflexiones
   aleatorias (todo elemento de W(E8) es un producto de ≤ 8 reflexiones; Carter 1972), separadas
   por (autovalores, ciclos sobre las 240 raíces). Con 3000 muestras por longitud salen **40
   clases de orden que divide a 6 (37 formas)**: 9 involuciones, 4 de orden 3 y 27 de orden 6. La
   lista no cambia entre 2000 y 6000 muestras.

**Controles:**

* el elemento regular de orden 6 (Coxeter⁵, forma 1⁴2⁻⁴3⁻⁴6⁴) se eleva a la clase de e(ρ/6),
  como dice el teorema de Kac sobre elementos regulares;
* −1 (Coxeter¹⁵) se eleva a la involución con centralizador Spin(16)/Z2;
* ningún par (clase, forma) alcanzable viola la cota h(kV) ≥ 1/3 + E_k(forma). Es la cota del peso
  del módulo torcido en el marco de w: los dos cálculos son independientes y coinciden.

**Resultado:**

| | clases |
|---|---|
| total (modulares) | 61 |
| pasan la cota de energías 6A | 33 |
| cumplen P1 | 20 |
| marcos 6A en módulos genéricos | 12 |
| marcos 6A en el punto su(3)³ (lista permisiva de core-56) | 14 |
| 6A (su(3)³) **y** P1 | **5** |
| … con energías exactamente (−1/6, −1/3, −1/2) | **3** (las tres son 6A ya en módulos genéricos) |

Ninguna clase 6A viola la cota de energías: es la misma comprobación de coherencia que en R914.

**Las cinco clases 6A + P1.** Etiquetas de Kac (E8₁ ; E8₂), forma gauge y grupo sin romper:

| nombre | Kac | energías | forma gauge (E8₁ × E8₂) | grupo |
|---|---|---|---|---|
| E1 | (0,0,0,0,0,0,1,0,1) ; (2,2,0,…) | exactas | 2¹6¹ × 1²3² | SO(10) × SU(2)² × SO(14) × U(1)² |
| E2 | (1,0,0,0,0,0,0,1,1) ; (0,…,0,2,0) | exactas | 1³2¹3⁻¹6¹ × 1⁻¹3³ | E6 × E6 × SU(3) × U(1)² |
| E3 | (1,1,1,0,…) ; (2,2,0,…) | exactas | 2¹6¹ × 1²3² | **SU(7) × SO(14) × U(1)³** (el de V\*) |
| E4 | (1,0,0,0,0,1,0,0,0) ; (1,1,0,0,0,0,0,1,0) | (−1/6, 0, 0) | solo en su(3)³ | SU(5) × SU(4) × SO(10) × SU(2) × U(1)³ |
| E5 | (2,0,0,0,0,0,1,0,0) ; (0,0,1,0,0,0,0,1,0) | (−1/6, 0, 0) | solo en su(3)³ | SO(10) × SU(3) × SU(6) × SU(3) × U(1)² |

Comprobación de una fila (E3): 6(V² − v²) con V = (−1/2, −1/3, −1/3, (1/6)⁵ ; −1/2, (1/6)⁷).
V² = (1/4 + 2/9 + 5/36) + (1/4 + 7/36) = 11/18 + 4/9 = 19/18, así que
6(19/18 − 7/18) = 6·12/18 = 4, que es par. Es el mismo V² que V\* (core-57 §1).

Confianza: **comprobado por código** (`test_r980_kac_classes_and_census`,
`test_r981_exact_classes`, `test_r982_tits_lifts_known_cases`,
`test_r982_lift_table_saturated_and_consistent`). La lista de clases de W(E8) sale de un
muestreo saturado, no de la tabla de Carter. La comparamos solo en recuentos: 9 involuciones,
4 clases de orden 3 (A₂, 2A₂, 3A₂, 4A₂).

## 4. R983: el barrido de líneas de Wilson

**Igual que core-57, adaptado a E8 × E8.** Sobre T⁶ = (red SU(3))³ con v = (1, 2, −3)/6:

* una línea W de orden 3 en el plano 2;
* dos líneas W5, W6 de orden 2 en el plano 3.

En cada E8 por separado:

* **orden 3**: restos {0, 1/3, 2/3}, con la elevación fijada por 3W ∈ D8. Esto ya cubre las
  clases W + s, porque s = (½)⁸ está en E8;
* **orden 2**: o bien enteras (restos {0, ½}, número par de ½), o bien espinoriales (restos
  {¼, ¾}, número par de ¾), con las dos elevaciones W y W + e₁ en cada caso.

Identificamos solo las permutaciones de coordenadas con la misma columna dentro de cada E8.
Filtramos en este orden:

1. la invariancia modular (reglas de core-47);
2. la forma 6A de los **12 giros locales** V_h = V + jW + a₅W5 + a₆W6 (cada uno es un par de clases
   de Kac, y el par debe ser 6A);
3. las cotas de energía con P1.

**Recuento:**

| clase | líneas W enumeradas | W modulares | W con 6A local | modelos 6A en los 12 puntos |
|---|---|---|---|---|
| E1 | 40 824 | 1517 | 467 | 1823 |
| E2 | 28 224 | 1049 | 435 | 748 |
| E3 | 40 824 | 1516 | 607 | 1364 |
| E4 | 113 400 | 4232 | 855 | 8288 |
| E5 | 52 920 | 1784 | 345 | 3147 |
| **total** | | | | **15 370** |

Como en core-57, **la cota de energías nunca elimina un modelo que ya tiene el marco 6A en los 12
puntos**. Todos los modelos evaluados cumplen la anomalía cúbica de todos los factores SU(n); es
la validación de las fases.

Evaluamos el espectro sin masa de **los 15 370 modelos, uno a uno** (unos 2 s por modelo de
media; E4 es el más caro).

## 5. R984–R985: qué sale dentro del marco 6A

**Cómo buscamos el Modelo Estándar** (como core-57, pero sin depender de la base):

* el color es un factor SU(3) completo (una componente A2: raíces c₁, c₂);
* el SU(2) débil es un factor SU(2) completo (una componente A1: raíz w);
* buscamos una raíz β de la red E8 × E8 (no hace falta que sobreviva) que cierre la cadena A4
  c₁ − c₂ − β − w.

La hipercarga es entonces Y = −(2c₁ + 4c₂ + 6β + 3w)/6. Comprobación: Y·c₁ = −(4 − 4)/6 = 0,
Y·c₂ = −(−2 + 8 − 6)/6 = 0, Y·w = −(−6 + 6)/6 = 0, Y·β = −(−4 + 12 − 3)/6 = −5/6, e
Y² = 5/6, así que k_Y = 2Y² = 5/3 (el suelo de R720). Pedimos además que Y sea perpendicular a
**todas** las raíces sin romper. Si β sobreviviera, el color y el SU(2) estarían en la misma
componente, así que en todas estas lecturas SU(5) está roto por las líneas de Wilson.

**Resultados** (`summary` en los datos):

| clase | modelos | lecturas SM con \|Q\| = 3 | familias SM exactas | bloques SU(5)₁ con 3 familias limpias |
|---|---|---|---|---|
| E1 | 1823 | 328 (todas con exóticos) | máx. 1 | 86 |
| E2 | 748 | 16 (todas con exóticos) | **2** (10 + 10 lecturas) | 52 |
| E3 | 1364 | 460 (todas con exóticos) | máx. 2 | 76 |
| E4 | 8288 | 1390 (todas con exóticos) | máx. 1 | 1 |
| E5 | 3147 | 622 (todas con exóticos) | máx. 1 | 377 |
| **total** | **15 370** | **2816** | **máx. 2** | **592** |

* **Ningún modelo da tres familias del Modelo Estándar con Y de tipo SU(5).** Cuando el índice
  de Q es 3, siempre hay exóticos quirales. Por ejemplo, en E1, SU(4)² × SU(3) × SU(2) × U(1)⁷
  con Y·T = 0 da 3 Q netos, pero también 4 tripletes (3, 1)_{1/6} y 4 singletes (1, 1)_{−1/2}.
  Son estados de carga eléctrica fraccionaria que vienen de los sectores torcidos, el efecto
  Wen–Witten de las líneas de Wilson.
* **El mejor Modelo Estándar es de 2 familias exactas** (E2 y E3): sin exóticos quirales y con
  Y·T = 0, es decir, Y no anómala. Por ejemplo, en E2 con grupo SU(3)³ × SU(2)² × U(1)⁸. En
  Spin(32)/Z2 (core-57) el máximo era 1.
* **SU(5)₁ con tres familias dentro del marco 6A sí existe**, en 592 bloques. Son 3 familias
  netas (10 + 5̄) sin 15 ni representaciones raras, dentro de componentes SU(5), SU(6) o SU(7). Pero a nivel 1 no hay adjunto sin masa: la
  materia sin torcer tiene p·V ∉ ℤ y las raíces de SU(5) tienen p·V ∈ ℤ. **Esa SU(5) no se puede
  romper con campos.**
* **SU(5)₂ diagonal**: imposible en E8 × E8 con Z6-II (R813, demostración simbólica de core-46).
  No lo buscamos.

Confianza: **comprobado por código, exacto** (`test_r985_recompute_stored_models`,
`test_r985_summary`). Hipótesis: hipercarga de tipo SU(5) a nivel 1, con el color y el SU(2) como
factores completos (k_Y = 5/3). Es la única opción por debajo de 1,7 con las cargas cuantizadas
(R720); la ventana de cargas confinadas (R730: 4/3 y 3/2) no se buscó aquí.

## 6. R986: SU(5) invertido y revisión de core-57

**SU(5) invertido.** En el SU(5) invertido (Barr 1982; Antoniadis, Ellis, Hagelin y Nanopoulos
1987) el grupo es SU(5) × U(1)_X y se rompe con un 10 + 1̄0̄, sin adjunto. La hipercarga es
Y = −(1/5)·Y_GG + u, donde Y_GG es la de Georgi–Glashow y u está en la dirección U(1)_X.

**Las cuentas.** El 10 contiene Q (Y_GG = 1/6), un antitriplete (Y_GG = −2/3) y un singlete
(Y_GG = 1). En el SU(5) invertido, ese antitriplete es d^c (Y = 1/3) y el singlete es ν^c (Y = 0):

* Q: −(1/5)(1/6) + u = 1/6 da u = 1/5;
* d^c: −(1/5)(−2/3) + u = 2/15 + 3/15 = 1/3 ✓;
* ν^c: −1/5 + 1/5 = 0 ✓.

**La búsqueda.** Para cada bloque SU(5)₁ con 3 familias:

1. elegimos los 10 de familia (multiplicidad total ≥ 3, en las dos orientaciones);
2. tomamos la u de norma mínima, perpendicular a todas las raíces sin romper, con u·p = ±1/5
   sobre esos 10 y u·T = 0;
3. calculamos el índice neto del Modelo Estándar con la Y invertida. Ese índice no depende de los
   vevs, mientras rompan SU(5) × U(1)_X hasta el Modelo Estándar.

**Resultado:** hay 531 modelos con un bloque de 3 familias. 347 dan alguna lectura invertida
(903 lecturas en total) y **ninguna es de 3 familias limpias**: todas tienen exóticos quirales. Hay
lecturas con k_Y dentro del presupuesto 1,26–1,7 (4/3, 17/12, 22/15, 181/125 y 5/3), todas con
exóticos.

Confianza: **comprobado por código** sobre esta búsqueda. No es exhaustiva: probamos solo la u de
norma mínima para cada conjunto de 10 de familia, no todo el espacio afín de soluciones.

**Revisión de core-57.** core-57 enumeraba las lecturas de Modelo Estándar con el signo de la raíz
débil fijado respecto al color, cambiando solo el signo global. Así perdía las lecturas en las que
la parte débil de Y tiene el signo opuesto: es otro A4 de la red y otra hipercarga. Con el
detector de esta nota:

* en los 138 modelos 6A de core-57, las lecturas pasan de 48 a 96;
* en las 250 completaciones de R924, de 46 a 92;
* en ambos casos el **|índice Q| máximo sigue siendo 1** y no aparece ninguna familia exacta.

**R922 y R925 se mantienen.** Confianza: **comprobado por código** (`recheck57` en los datos).

## 7. R987: veredicto

**No hay un modelo E8 × E8 de tres familias del Modelo Estándar dentro del marco 6A** en la
construcción barrida: T⁶/Z6-II sobre la red SU(3)³, las 5 clases 6A con P1 y todas las líneas de
Wilson discretas. Como no hay modelo, no hay grupo, ni k_Y, ni exóticos, ni Yukawa del top que
dar. Por eso esta nota no hace ninguna afirmación sobre acoplamientos: la regla de la literatura
(`core_fiftyeight.rules_ok_lit`, R930) no hace falta. Lo más cerca:

* **dentro del marco 6A, SU(5)₁ con 3 familias exactas**, irrompible (como los puntos 5/3
  asimétricos de R804);
* **dentro del marco 6A, el Modelo Estándar de nivel 1 con 2 familias exactas**, sin exóticos y
  con Y no anómala (E2, E3). En Spin(32)/Z2 se llegaba solo a 1.

**Qué condición lo mata, precisamente.** No es la forma 6A: con ella caben 3 familias de SU(5)₁.
Es **la ruptura de SU(5) conservando las 3 familias**:

* ningún vev puede romperla (no hay adjunto a nivel 1; SU(5)₂ es imposible por R813);
* las líneas de Wilson que la rompen dentro del marco 6A dejan como mucho 2 familias limpias;
* la vía invertida deja exóticos quirales.

Comparado con Spin(32)/Z2: **allí falla antes** (2 familias de SU(5)₁ como máximo en el marco 6A).
**En E8 × E8 se llega más lejos**, hasta las 3 familias de SU(5)₁, y se choca con la misma pared
que en todos los puntos 5/3.

Confianza del veredicto: **argumento físico** sobre resultados comprobados por código.
Hipótesis:

* red SU(3)³ y líneas de Wilson discretas;
* un representante de V por clase. No barremos los «modelos hermanos» con V + λ, que cambian la
  torsión discreta (Ploger, Ramos-Sánchez, Ratz y Vaudrevange, hep-th/0702176);
* marcos producto (los marcos que mezclan geometría y gauge, la salvedad de R913, no están
  cubiertos);
* hipercarga de tipo SU(5) a nivel 1, más la búsqueda invertida de norma mínima.

## Siguiente paso

* **Torsión discreta / modelos hermanos** sobre E2 y E3 (las clases con 2 familias exactas de
  Modelo Estándar): V → V + λ cambia las fases sin cambiar la clase de V.
* **Romper la SU(5)₁ con 3 familias fuera del nivel 1**: la vía de core-42 (niveles más altos del
  color y del SU(2)) en los bloques de E1–E5.
* **La ventana de cargas confinadas** (R730, k_Y = 4/3 y 3/2) sobre los modelos de 3 Q con
  exóticos fraccionarios: los exóticos de carga 1/6 podrían quedar confinados por un grupo oculto.

## Referencias

* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., cap. 8 (automorfismos de orden finito,
  etiquetas de Kac).
* T. A. Springer, Invent. Math. 25 (1974) 159 (elementos regulares de los grupos de Weyl). Que la
  elevación de un elemento regular de orden m sea conjugada a e(ρ/m) es un resultado conocido
  (generaliza el de Kostant para el elemento de Coxeter); aquí solo lo usamos como control
  numérico, sin depender de la referencia exacta.
* R. W. Carter, Compositio Math. 25 (1972) 1 (clases de conjugación del grupo de Weyl).
* I. B. Frenkel y V. G. Kac, Invent. Math. 62 (1980) 23 (cociclo de la construcción de red).
* L. E. Ibáñez, H. P. Nilles y F. Quevedo, Phys. Lett. B 187 (1987) 25 (líneas de Wilson).
* S. M. Barr, Phys. Lett. B 112 (1982) 219; I. Antoniadis, J. Ellis, J. Hagelin y D. V.
  Nanopoulos, Phys. Lett. B 194 (1987) 231 (SU(5) invertido).
* F. Ploger, S. Ramos-Sánchez, M. Ratz y P. K. S. Vaudrevange, arXiv:hep-th/0702176 (torsión
  discreta y modelos hermanos).
* X.-G. Wen y E. Witten, Nucl. Phys. B 261 (1985) 651 (cargas fraccionarias).
