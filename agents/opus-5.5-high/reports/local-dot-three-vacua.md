# Los modelos de tres familias N = 1 en las redes de dot: ¿pueden dar las tres fuerzas?

Tarea `dot-three-vacua`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de `local-dot-bridge` c665f5a7.
Identificadores propuestos: R6430 a R6439.

## Resultado

**Golay con k_Y = 13/3, el último que quedaba, cae a orden cúbico** (segunda parte, al final). Todos los acoplos cúbicos
entre campos θ² son exactamente cero: ni los tripletes D, ni los octetos, ni el top reciben masa a ese orden. A órdenes
superiores ninguna simetría gauge separa los dobletes de los tripletes.

**Las fuerzas solas:** los dos casos de 0110 caen; los dos de golay y los dos de 1010 pasan el criterio escrito, en una
esquina: es una condición muy concreta sobre las masas, no una predicción.

| caso | un lazo (A) | dos lazos (A) | con tripletes ≥ 10¹⁶ GeV (C), un lazo | veredicto |
|---|---|---|---|---|
| golay 13/3, masas libres | pasa, holgura 2,6 | pasa | pasa, holgura 2,5 | pasa las fuerzas; cerrado a orden cúbico |
| golay 13/3, **una sola masa de compañeras** | **no cumple: falla por 0,65** | error 0,18 | falla por 0,87 | **no cumple el criterio** (límite 0,5 a un lazo) |
| golay 5/3 | pasa, holgura 2,6 | pasa | pasa, holgura 2,5 | sus tripletes no pueden ser pesados con supersimetría |
| 1010 14/3 | pasa, holgura 4,0 | pasa | **falla por 5,9** | exige tres parejas de tripletes ligeras |
| 1010 8/3 | pasa, holgura 4,0 | pasa | **falla por 5,9** | igual |
| 0110 17/3 | **falla por 10,5** | no hace falta | falla por 13,8 | **cerrado** |
| 0110 8/3 | **falla por 4,8** | no hace falta | falla por 7,7 | **cerrado** |

«Holgura» es cuánto se puede mover el objetivo, en 1/α y en cualquier dirección, sin salir de lo alcanzable exactamente.
«Falla por» es el error mínimo. Todo con umbrales de cuerda nulos (*numerical*).

**La condición de golay:** hacen falta las **tres** parejas de dobletes débiles ligeras (la de Higgs y dos más) y, a la
vez, las tres parejas de tripletes de color que las acompañan muy pesadas. Si pesan lo mismo, falla por 2,8 (por 5,7
con compañeras de 1 a 10 TeV). La simetría gauge **no** las separa.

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
- Los grupos con carga permiten a orden cúbico Q Q D y uᶜ eᶜ D para esos tripletes. En 1010 también hay tres estados
  neutros sin explicar, así que puede faltar un factor oculto que los prohíba. No se han calculado los coeficientes ni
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

> **Corrección (segunda parte).** Esta sección usó el grupo que daba `dot-bridge`, al que le falta un SU(2) oculto de nivel
> 4. Con él, los productos cúbicos de S, Φ, D, los octetos, el top y Q Q D que aquí se llamaban «permitidos» **son cero**.
> Lo marcado abajo como «orden cúbico» queda retirado. Siguen valiendo las cargas, la estructura de trinificación, los
> dos argumentos de D-planitud (solo usan los U(1) y los SU(2) con carga) y que nada separa D de Φ.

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
- R6433 (numerical): *Golay (2,1): the couplings need the three triplet pairs D at least 2.6e6 times heavier than the two extra doublet pairs; equal masses miss by 2.8* (el enunciado anterior, con S D dᶜ permitido a orden cúbico, era falso)
- R6434 (symbolic): *Golay with k_Y = 5/3: D-flatness keeps three colour triplet pairs massless while supersymmetry and hypercharge are unbroken*
- R6435 (symbolic): *Golay with k_Y = 13/3: the right-handed SU(2) is unbroken down to the supersymmetry-breaking scale*
- R6436 (symbolic): *Golay with k_Y = 5/3 contains charges 1/6 and neutral colour triplets*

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

### Respuesta: **no**, a orden cúbico

No existe ningún vev S con g·S ≠ 0, porque g_A = 0. Y λ_ABC = 0 también. Los dobletes quedan ligeros, sí, pero los
tripletes D también, y con ambos ligeros las fuerzas fallan por 2,8.

**Por qué** (*symbolic*). Las tres copias no son copias sueltas: son un **triplete de un SU(2) oculto de nivel 4** que
`dot-bridge` no vio, porque sus bosones no llevan carga bajo el Cartan de rango 14. Viene de un SU(3) de las raíces que θ
invierte (α → −α) y deja reducido a SO(3). El recuento exacto lo confirma: 346 fermiones = 303 quirales con carga + 26
gauginos con carga + 14 del Cartan + **3** neutros. El rango total es 15, no 14.

- **S D dᶜ:** S es triplete y D, dᶜ son singletes. No hay invariante: g_A = 0.
- **S Φ Φ:** el único invariante de tres tripletes es ε_ABC, antisimétrico. Pero Φ_B Φ_C, con sus índices débiles
  contraídos, es simétrico en B y C. La suma es cero: **λ_ABC es totalmente antisimétrico y se anula**.

**Dos métodos** ([`e6_dot_golay_cubic.py`](../scripts/e6_dot_golay_cubic.py),
[salida](../data/e6_dot_golay_cubic.txt)):

1. *Simetría.* A la izquierda θ² es un simple desplazamiento, así que su subsector tiene grupo SU(3)¹¹ y 18 multipletes
   de dimensión 27, cada uno un triplete de tres SU(3). El campo de giro derecho es único (D₂ = 1).
2. *Directo.* Se recorren todos los pares de los 486 vectores izquierdos. p₁ + p₂ + p₃ = 0 solo ocurre dentro de un
   mismo multiplete. Con los signos de cociclo explícitos hay un invariante para tres campos distintos y **ninguno**
   para un campo que conmuta consigo mismo, en los 18 casos.

**Consecuencia:** todo el superpotencial cúbico θ²θ²θ² es cero. No ha hecho falta la regla de cargas R ni sus fases γ:
solo podrían prohibir más términos. No se han evaluado.

### Con el mismo vacío: top, familias y protón

Todo a orden cúbico es cero (*symbolic*): Q uᶜ H, Q dᶜ H, Q Q D, y la masa de los octetos. uᶜ eᶜ D no aparece entre los
productos invariantes.

- **Top:** el primer orden que admiten gauge y sectores es 5, con dos campos neutros de θ³. El Yukawa lleva al menos dos
  factores v/M_s: con v = 0,3 M_s sale del orden de 0,1 por el coeficiente, frente a 0,5 necesario (*heuristic*).
- **SU(3) de familia:** si esos dos campos son tripletes de familia, un término tiene rango uno: una sola familia pesada
  a ese orden. Es sugerente, pero no hay coeficiente calculado.
- **Protón:** Q Q D y Q L dᶜ entran a la vez que el top, a orden 5. No hay protección propia.

### Órdenes superiores, y qué supuesto habría que quitar

La pregunta 3 pedía esto solo si la respuesta era sí. Se da lo mínimo para decir dónde está la salida (*symbolic*, solo
invariancia gauge completa y suma de sectores):

| orden | masa de D | masa de los dobletes |
|---|---|---|
| 3 | cero | cero |
| 4 | D dᶜ Y Z, con Y, Z tripletes del SU(3) oculto en θ | Φ Φ Y Z, con los mismos Y, Z |
| 5 | S con dos campos de θ³ (2 tipos) | los mismos 2 tipos |

- **Nada gauge los separa, a ningún orden.** D dᶜ y la traza Σ_B Φ_B Φ_B tienen los mismos números bajo todo el grupo,
  y también el mismo sector. Todo operador que dé masa a D puede dar masa a los tres pares de dobletes.
- Si el coeficiente α de esa traza no es cero, la matriz de dobletes no puede ser nula, porque su traza es 3α. Un rango 1
  pide además un ajuste entre términos, y con un solo par extra las fuerzas ya fallan por 1,1.
- **Lo que las fuerzas exigen:** M_D/M_dobletes ≥ 2,6·10⁶ con compañeras libres y ≥ 2,6·10¹⁴ con compañeras de 1 a 10 TeV
  (*numerical*, un lazo, error 0,5). Así que α tendría que anularse a cada orden bajo hasta esa precisión.

**Golay queda cerrado a orden cúbico.** La salida tendría que quitar uno de estos supuestos:

1. **Orden cúbico** (el único natural): masa de D a orden 4 o 5 **y** traza de dobletes nula. Haría falta una regla de
   cuerda que distinga D de Φ sin ser gauge. No se conoce ninguna y no se ha buscado.
2. **Supersimetría:** no ayuda a D; las masas blandas no pasan de unos 10¹² GeV.
3. **Umbrales de cuerda nulos:** con D y dobletes a la misma masa hacen falta al menos 2,3 en alguna 1/α.

Cambiar la dirección del vev de S **no** es una salida: el resultado vale para cualquier S.

### Límites

- La anulación cúbica vale para todos los campos θ² de este modelo, en el punto calculado y a nivel de árbol.
- Los órdenes 4 y 5 son necesarios, no suficientes: ni coeficientes, ni cargas R, ni F-planitud.
- La asignación de espines del SU(2) oculto en θ y θ³ (dobletes) sale de los pesos conformes y los recuentos 2 y 4; no se
  ha construido el operador.
- No se da ningún vev D-plano para todo el grupo: con la respuesta «no» no hace falta.
- **Puede afectar a otros modelos** de estas redes: 1010 tiene también 3 estados neutros de más y 0110 tiene 8 más allá
  del Cartan. Sin identificar.

### Propuestas de registro

- R6437 (symbolic): *N = 1 golay (2,1): the three copies are a triplet of a hidden SU(2) at level 4; the gauge group has rank 15*
- R6438 (symbolic): *N = 1 golay (2,1): every cubic coupling of three theta^2 fields vanishes, including S D dᶜ, S Φ Φ, Q uᶜ H and Q Q D*
- R6439 (symbolic): *N = 1 golay (2,1): D dᶜ and Tr Φ Φ have the same gauge and sector charges, so no gauge symmetry splits triplets from doublets at any order*

### Siguiente paso exacto

No recomiendo buscar vacíos de golay. Si alguien quiere apurarlo, hay un solo cálculo barato: el cociente de los
coeficientes de orden 4 de D dᶜ Y Z y (Φ·Φ) Y Z. Si el segundo no es cero, el modelo cae también ahí. Más útil para todas
las líneas: que `dot-bridge` y los barridos cuenten los bosones gauge neutros que θ invierte, porque cambian las reglas.
