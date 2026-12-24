# Los modelos de tres familias N = 1 en las redes de dot: ¿pueden dar las tres fuerzas?

Tarea `dot-three-vacua`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de `local-dot-bridge` c665f5a7.
Identificadores propuestos: R6430 a R6439.

## Resultado

**Los dos casos de 0110 caen. Los dos de golay y los dos de 1010 pasan el criterio escrito, pero solo golay con
k_Y = 13/3 sigue en pie al mirar el protón y las simetrías.** Y pasa por una esquina: es una condición muy concreta
sobre las masas, no una predicción.

| caso | un lazo (A) | dos lazos (A) | con tripletes ≥ 10¹⁶ GeV (C), un lazo | veredicto |
|---|---|---|---|---|
| golay 13/3 | pasa, holgura 2,6 | pasa | pasa, holgura 2,5 | **sigue en pie**, falta una condición (abajo) |
| golay 5/3 | pasa, holgura 2,6 | pasa | pasa, holgura 2,5 | sus tripletes no pueden ser pesados con supersimetría |
| 1010 14/3 | pasa, holgura 4,0 | pasa | **falla por 5,9** | exige tres parejas de tripletes ligeras |
| 1010 8/3 | pasa, holgura 4,0 | pasa | **falla por 5,9** | igual |
| 0110 17/3 | **falla por 10,5** | no hace falta | falla por 13,8 | **cerrado** |
| 0110 8/3 | **falla por 4,8** | no hace falta | falla por 7,7 | **cerrado** |

«Holgura» es cuánto se puede mover el objetivo, en 1/α y en cualquier dirección, sin salir de lo alcanzable exactamente.
«Falla por» es el error mínimo. Todo con umbrales de cuerda nulos (*numerical*).

**La condición de golay:** hacen falta las **tres** parejas de dobletes débiles ligeras (la de Higgs y dos más) y, a la
vez, las tres parejas de tripletes de color que las acompañan muy pesadas. Si pesan lo mismo, falla por 2,8 (por 5,7
con compañeras de 1 a 10 TeV). La simetría gauge **no** las separa: el mismo campo da masa a unas y a otras.

## Criterio de aceptación (escrito y subido antes de calcular)

**Seis casos:** golay (k₃, k₂) = (2, 1) con k_Y = 13/3 y 5/3; 1010 (1, 2) con 14/3 y 8/3; 0110 (1, 1) con 17/3 y 8/3.

**Un caso sobrevive** solo si las tres constantes salen con un error de como mucho 0,5 en cada 1/α a un lazo **y** de
como mucho 1 a dos lazos. Si no, queda cerrado para umbrales de cuerda nulos, y se da el error mínimo.

1. Datos en M_Z: 1/α₃ = 1/0,118; 1/α = 127,95; sen²θ = 0,2312. El error es el mayor de |1/α_i(M_s) − k_i/α_st|.
2. M_s = 5,27·10¹⁷ GeV · g_st, con g_st² = 4π α_st. Se recorre 1/α_st desde 1 (permisivo); se dice aparte qué queda
   con 1/α_st ≥ 5 y se comprueba que ninguna constante diverge por debajo de M_s.
3. Extras: solo los del espectro real, con sus cargas reales, y una masa libre por tipo entre 1 TeV y M_s. Una de las
   parejas de dobletes es el par de Higgs. Compañeras supersimétricas: una masa por tipo entre 1 TeV y 10¹² GeV.
   Los vectores sin masa con hipercarga reciben una masa entre 1 TeV y M_s y se comen su pareja quiral.
4. Tres niveles de exigencia: **A**, solo lo anterior. **B**, además color ≥ 2,5 TeV. **C**, además tripletes de carga
   normal ≥ 10¹⁶ GeV (protón) y carga fraccionaria ≥ 10¹² GeV (reliquias). El veredicto usa A; B y C se dan siempre.
5. Dos métodos por veredicto: programa lineal, y certificado dual comprobado con racionales o barrido explícito.
6. Se da el tamaño de la región permitida (holgura y fracción de asignaciones al azar), y el umbral de cuerda que
   cambiaría cada veredicto.
7. La fase 2 (vacío) solo se hace para los casos que sobrevivan. Si caen los seis, se para.

**Precisiones, posteriores al cálculo.** A dos lazos se ha recorrido 1/α_st desde 5, no desde 1. El veredicto usa A,
como estaba escrito, aunque A resulta demasiado blando: deja pasar tripletes de color a 1 TeV. Por eso la tabla da C al
lado, sin cambiar la regla.

## Fase 1. Las fuerzas

### Cómo se ha calculado

- Cada extra real con su carga; los coeficientes suman exactamente los b del espectro completo de `local-dot-bridge`.
- **Método 1:** programa lineal. **Método 2:** el conjunto alcanzable es un poliedro cuyas caras se enumeran todas con
  racionales (los logaritmos entran como decimales). Coinciden mejor que 10⁻⁶ en los 36 casos comparados.
  Script: [`e6_dot_three_forces.py`](../scripts/e6_dot_three_forces.py); salida:
  [`e6_dot_three_forces.txt`](../data/e6_dot_three_forces.txt).
- **Dos lazos** ([`e6_dot_three_forces2.py`](../scripts/e6_dot_three_forces2.py),
  [salida](../data/e6_dot_three_forces2.txt)): coeficientes generales campo a campo, que reproducen las matrices del
  Modelo Estándar y del MSSM, con el Yukawa del top. Las masas halladas se integran de nuevo con otro integrador: mismo
  error con tres decimales. El valor dado es alcanzado, no se demuestra que sea el mínimo.

### Golay (2, 1)

Las dos hipercargas dan lo mismo porque la hipercarga se ajusta sola con extras. Quien manda es la relación entre color
y débil: 1/α₃ = 2/α₂.

| compañeras supersimétricas | un lazo | dos lazos |
|---|---|---|
| cada tipo libre, 1 TeV a 10¹² GeV | exacto, 1/α_st de 14,7 a 20,2 | exacto; error ≤ 1 de 12,25 a 20,75 |
| cada tipo libre, 1 a 10 TeV (color ≥ 2,5) | error 0,40, 1/α_st = 14,5 | exacto, 1/α_st = 13,75 |
| todas a una sola masa | error 0,65 (0,87 con color ≥ 2,5 TeV) | error 0,17 a 0,18, a unos 2 TeV |

- **Con una sola masa no pasa el criterio** (0,65 > 0,5 a un lazo). Con masas repartidas entre 1 y 10 TeV sí.
- **Los octetos deben pesar más de 7·10¹⁴ GeV.** Con compañeras de 1 a 10 TeV, todo lo coloreado queda cerca de M_s.
- **Los dos pares de dobletes extra**: hasta 2·10⁹ GeV con compañeras libres (un lazo). Con compañeras de 1 a 10 TeV,
  el error a dos lazos crece así con su masa mínima: 0,0 (1 TeV), 0,3 (10 TeV), 0,7 (100 TeV), 1,35 (1000 TeV). Es
  decir, **partículas nuevas por debajo de unos cientos de TeV**.
- Con un solo par extra el error es 1,1 (4,0 con compañeras de 1 a 10 TeV); con ninguno, 4,7 (7,6).
- **k_Y = 13/3** necesita además al menos dos de los tres pares de vectores W de carga ±1 por debajo de M_s (hasta
  5·10¹¹ GeV de media con compañeras libres). Con uno falla por 1,6; con ninguno, por 5,6.
- La pista del padre (1/α_st ≈ 13,8, D₃ ≈ 0, D₂ ≈ 12, D_Y ≈ 14) es correcta a grandes rasgos.

### 1010 (1, 2)

- Solo funciona si las tres parejas de tripletes tipo d son ligeras: media por debajo de 10⁹ GeV con compañeras libres,
  y de 10⁵ GeV con compañeras de 1 a 10 TeV.
- La simetría gauge permite a orden cúbico Q Q D y uᶜ eᶜ D para esos tripletes. No se han calculado los coeficientes ni
  la vida del protón: es un peligro serio, no una exclusión demostrada.
- Ningún producto cúbico invariante contiene uᶜ y un doblete de Higgs: el top no tiene Yukawa a ese orden (*symbolic*).

### 0110 (1, 1)

- 17/3: la hipercarga obliga a un acoplo de cuerda fuerte y solo hay una pareja de tripletes para acompañar al color.
- 8/3: el mismo problema, más suave.

### Tamaño de la región y umbrales

- **Al azar no sale nunca.** En 1 560 000 asignaciones por caso y variante (cada masa uniforme en el logaritmo) ninguna
  cumple 0,5. La esquina existe, pero no es típica con ese reparto; otro reparto daría otra cifra.
- **Umbral de cuerda que cambiaría cada veredicto** (cambio en alguna 1/α, tras reajustar masas y acoplo):
  0110 17/3, al menos 10,0; 0110 8/3, al menos 4,3; 1010 con tripletes pesados, al menos 5,4. Al revés, golay con
  compañeras libres aguanta cualquier umbral de hasta 3,0; con compañeras de 1 a 10 TeV, uno adverso de 0,1 ya la
  saca del límite a un lazo.
- **Fuera del cálculo:** los umbrales reales, los acoplos ocultos y Yukawas exóticos a dos lazos (Q es triplete de un
  SU(3) extra: hasta unos 0,5 en 1/α₃ si no se rompe, *heuristic*), el umbral del top y el cambio de esquema (< 0,1).

## Fase 2. ¿Puede salir ese contenido de un vacío? (golay)

Datos: [multipletes con todas sus cargas](../data/e6_dot_golay_flavour.txt),
[productos invariantes](../data/e6_dot_golay_couplings.txt), [vevs D-planos](../data/e6_dot_golay_dflat.txt).

**Una estructura limpia** (*symbolic*, leída de las cargas). El sector θ² son dos copias de «trinificación»,
SU(3)_c × SU(3) × SU(3) con cada SU(3) no de color roto a SU(2) × U(1). La primera contiene las tres familias, tres
pares de dobletes de Higgs y tres pares de tripletes D. La segunda no toca la fuerza débil. Las tres familias son un
triplete de un SU(3) de familia.

- **Octetos:** no son quirales bajo ningún U(1), sino (8, 3) bajo SU(3) de color × un SU(3) oculto. Reciben masa a orden
  cúbico de un 6̄ neutro del SU(3) oculto, que existe tres veces.
- **Segunda copia** (6 parejas d y 3 u con 13/3; los 9 tripletes de carga 0 con 5/3): masa a orden cúbico con vevs que
  admiten D-planitud en los U(1).
- **Tripletes D de la primera copia:** a orden cúbico, S D dᶜ. El mismo S da S Φ Φ, donde Φ son los tres pares de Higgs.
  Son invariantes a la vez, siempre. Separarlos depende de coeficientes de cuerda no calculados. D no puede ser ligero
  sin más: Q Q D también está permitido a orden cúbico.
- **Top:** Q uᶜ H es invariante a orden cúbico en los dos casos. Pero el SU(3) de familia hace iguales las masas de
  top, charm y up a ese orden: hay que romperlo mucho. Con 13/3 hay además una simetría izquierda-derecha que iguala
  up y down.

**Con k_Y = 5/3 hay un obstáculo** (*symbolic*, con programa lineal que coincide). La masa de D y la de los tres pares de
Higgs exigen el vev de un doblete concreto, con cargas (0, 2, 0, −1). Ningún otro campo neutro compensa su término D, y
no hay término de Fayet-Iliopoulos. Así que, mientras haya supersimetría e hipercarga, **los tres D quedan sin masa a
todo orden**. Solo podrían ganarla al romperse la supersimetría (aquí, por debajo de unos 10¹² GeV). Queda fuera de C.

**Con k_Y = 13/3 ese obstáculo no existe para D:** S = (0, 2, 0, 2) sí puede tener un vev D-plano. En cambio, el doblete
(0, 2, 0, −1) sigue sin poder: un par de W de carga ±1, el del SU(2) derecho, **no tiene masa hasta que se rompe la
supersimetría**. Las fuerzas lo toleran. El modelo sería izquierda-derecha hasta esa escala, con W′ alcanzable si las
compañeras están a pocos TeV.

**Cargas fraccionarias.** Con 5/3 hay singletes de carga ±1/6 y ±1/2 y tripletes de color de carga 0 y ±1/6. El informe
`local-dot-bridge` solo decía ±1/2: **hay que corregirlo**. La más ligera de carga fraccionaria es estable. Si alguna vez
se produjo en el universo caliente, es un problema grave salvo masa muy por encima de la temperatura de recalentamiento
o confinamiento oculto; no se ha calculado su abundancia. Con 13/3 no hay ninguna. Los 10¹² GeV de C son ilustrativos.

## Qué no se ha demostrado

- No hay vacío: ni F-planitud, ni coeficientes, ni reglas de selección de cuerda. «D-plano» solo cubre los términos del
  Cartan, que es condición necesaria.
- No se han calculado umbrales de cuerda, vida del protón, espectro supersimétrico, dilatón ni reliquias.
- No contradice ningún R-ID. Matiza R6348 (propuesto): «ninguna masa común» es cierto, pero con masas distintas sí hay
  solución en golay y 1010, y sus cargas raras no son solo semienteras.

## Propuestas de registro (sin tocar `registry.toml`)

- R6430 (numerical): *N = 1 models on Dot's lattice 0110: no masses of the real extras give the measured couplings at one loop without string thresholds (least miss 10.5 and 4.8)*
- R6431 (numerical): *Golay (2,1) reaches the measured couplings at one and two loops only with two extra doublet pairs light and octets above 7e14 GeV*
- R6432 (numerical): *1010 (1,2) needs three light pairs of colour triplets; miss 5.9 if they are above 1e16 GeV*
- R6433 (symbolic): *Golay (2,1): gauge symmetry allows S D dᶜ and S Φ Φ together, so it cannot split triplets from doublets; equal masses miss by 2.8*
- R6434 (symbolic): *Golay with k_Y = 5/3: D-flatness keeps three colour triplet pairs massless while supersymmetry and hypercharge are unbroken*
- R6435 (symbolic): *Golay with k_Y = 13/3: the right-handed SU(2) is unbroken down to the supersymmetry-breaking scale*
- R6436 (symbolic): *Golay with k_Y = 5/3 contains charges 1/6 and neutral colour triplets*

## Siguiente paso exacto

Solo golay con k_Y = 13/3. Calcular los coeficientes cúbicos θ²θ²θ² de S_A Φ_B Φ_C (3 × 3 × 3) y de S_A D dᶜ, con las
reglas de selección de puntos fijos. **Pregunta de sí o no:** ¿hay un vev S ≠ 0 que dé masa a D y deje la matriz
Σ_A λ_ABC S_A nula? Si no, golay queda cerrado sin buscar vacíos (a orden cúbico). Si sí, comprobar los órdenes
siguientes, que deben dejar los dobletes extra por debajo de 10⁹ GeV.

## Segunda parte: ¿se pueden separar los dobletes de los tripletes? (golay, k_Y = 13/3)

### Criterio (escrito y subido antes de calcular)

Campos: S_A = singlete (0, 2, 0, 2), Φ_B = pares de Higgs, D y dᶜ. Acoplos: λ_ABC S_A Φ_B Φ_C y g_A S_A D dᶜ.

1. **Sí** solo si hay un vev S ≠ 0 con g·S ≠ 0 y con la matriz Σ_A λ_ABC S_A nula. Un rango 1 se da aparte: deja dos
   pares ligeros, y a un lazo eso falla por 1,1, así que no cumple el criterio de fuerzas. Rango 2 o 3 es **no**.
2. Ese vev debe formar parte de un vev D-plano para todo el grupo, también fuera del Cartan, que conserve
   SU(3) × SU(2) × Y. Se da un ejemplo explícito o se dice que falta.
3. Los coeficientes se obtienen por dos vías independientes. Una es directa, con los vectores izquierdos de 22
   dimensiones del sector θ² y sus signos de cociclo. La otra usa la simetría gauge mayor del subsector θ².
4. Con el mismo vev: Yukawa del top, SU(3) de familia, Q Q D y uᶜ eᶜ D.
5. Si es sí, los términos superiores más bajos que dan masa a los dobletes y su tamaño frente a 10⁹ GeV. Si es no,
   golay queda cerrado a orden cúbico y se dice qué supuesto habría que quitar.
