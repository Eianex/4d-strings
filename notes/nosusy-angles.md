# R360–R364, R398 · Ángulos sin supersimetría: ¿sigue saliendo D = 4 del patrón 6A?

Registros R360–R364, R398. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-10.md](core-10.md) (R303–R308), [core-12.md](core-12.md) (R315–R319),
[core-13.md](core-13.md) (R340–R343) y [core-9.md](core-9.md) (R251, R302). Solo usamos los primos
2 y 3. Código: [`src/strings4d/nosusy_angles.py`](../src/strings4d/nosusy_angles.py) (y una
generalización de `block_signatures` y `_right_charpoly` en
[`core_nine.py`](../src/strings4d/core_nine.py) para cualquier giro registrado; los giros
antiguos dan lo mismo). Pruebas: [`tests/test_nosusy_angles.py`](../tests/test_nosusy_angles.py)
(6 rápidas, unos 12 s; 1 lenta con `STRINGS4D_SLOW=1`, unos 25 s). Todo es exacto: fracciones y
enteros.

## Resumen para todos

**De dónde venimos.** En nuestra cuerda, el lado «izquierdo» tiene 24 direcciones que el modelo
6A gira con el patrón 1²2²3²6²: dos ciclos de longitud 1, dos de 2, dos de 3 y dos de 6
(2·1 + 2·2 + 2·3 + 2·6 = 24). El lado «derecho» tiene 3 planos internos, y el giro los rota
ángulos t₁, t₂ y t₃ (en fracciones de vuelta). Hasta ahora elegíamos esos ángulos pidiendo
**supersimetría del espacio-tiempo**: que t₁ + t₂ + t₃ sea un número entero (con signos
adecuados). Así salían Z6-I = (1/6, 1/6, −1/3) y Z6-II = (1/6, 1/3, −1/2), los dos con N = 1.

**Qué cambia.** El propietario nos pide (16 de diciembre) no exigir esa supersimetría: nadie ha
visto un selectrón. Se mantiene la supersimetría *de la hoja de mundo*, que es la que da los
fermiones. Existen cuerdas estables sin supersimetría, como la heterótica SO(16) × SO(16) sin
taquiones (Álvarez-Gaumé, Ginsparg, Moore y Vafa, 1986; Dixon y Harvey, 1986; literatura).

**Lo que sale, en palabras llanas.**

1. **Hay 19 juegos de ángulos posibles** con los primos 2 y 3 (cada plano gira 0, 1/6, 1/3 o
   1/2 de vuelta, sin contar el orden ni el signo). Tres dan N = 2, tres dan N = 1 y **trece dan
   N = 0**, es decir, ninguna supersimetría. *Comprobado por código.*
2. **Un detalle con los fermiones.** Girar un plano una vuelta completa no hace nada a un
   vector, pero cambia el signo de un espinor (por eso decimos que el electrón tiene «espín 1/2»).
   Si un número impar de planos gira 1/6 o 1/2, aplicar el giro 6 veces devuelve los bosones a su
   sitio pero cambia el signo de los fermiones: g⁶ = (−1)^F. Le pasa a 10 de los 13 juegos con
   N = 0. Esos modelos son de la familia de SO(16) × SO(16), donde el giro va pegado a (−1)^F.
   *Comprobado por código.*
3. **La condición de «niveles» del vacío ya no distingue ángulos.** Los 19 juegos pasan esa
   prueba con 6A. Solo importa el orden total del giro: 6 (las mismas 23 formas izquierdas de
   siempre) o 12 (51 formas, que incluyen las 23). *Comprobado por código.*
4. **Modelos explícitos.** Para los 9 juegos de orden 6 construimos redes explícitas del modelo
   6A, sin raíces, que pasan todas las comprobaciones de consistencia que sabemos hacer. Existen
   en **D = 3, 4, 5 y 6**. En D = 4 hay **tres modelos 6A sin supersimetría**: ángulos
   (1/3, 0, 0), (1/2, 1/6, 0) y (1/2, 1/2, 1/3). Los 10 juegos del punto 2 obligan a la red a
   «doblar» el orden del giro, y eso queda fuera de lo que comprueba nuestro código: están
   **abiertos**. *Comprobado por código (los 9) + argumento de la literatura (Nikulin) para los 10.*
5. **¿Sigue saliendo D = 4?** **No sale solo de la consistencia.** Sin supersimetría, 6A vive
   igual de bien en D = 3, 4, 5 y 6, que es el mismo rango que con supersimetría. D = 4 es la
   mayor dimensión en la que se pueden girar **los tres** planos. Lo que sí es nuevo: si se pide
   la condición L de core-10 (cada campo del trío se transforma como su propio plano) y que el
   giro tenga el mismo orden sobre bosones y fermiones (sin (−1)^F escondido), **la supersimetría
   N = 1 sale sola** y D = 4 también. Antes era al revés: se ponía N = 1 a mano. La condición T
   (los ángulos son exactamente 1/6, 1/3 y 1/2) sigue eligiendo Z6-II sin necesidad de
   supersimetría. *Comprobado por código + aritmética elemental.*
6. **Taquiones** (partículas de masa al cuadrado negativa, que harían inestable el vacío). Los
   tres modelos N = 0 de orden 6 tienen candidatos evidentes en algunos sectores torcidos. No los
   calculamos aquí: lo hace un agente hermano. *Señal, no resultado.*

| Registro | Contenido | Confianza |
|---|---|---|
| R360 | 19 giros derechos (ángulos en {0, 1/6, 1/3, 1/2} por plano, salvo orden y signo): N = 2 en 3, N = 1 en 3 (Z3, Z6-I y Z6-II), N = 0 en 13. El orden sobre espinores es M = 2N_b (g^{N_b} = (−1)^F) exactamente cuando un número impar de planos tiene ángulo 1/6 o 1/2: 10 giros, todos con N = 0. N = 0 con M = N_b: (1/3, 0, 0), (1/2, 1/6, 0) y (1/2, 1/2, 1/3) | comprobado por código (exacto) |
| R361 | 6A ajusta niveles del vacío con los 19 giros, en todos los sectores del grupo (orden T = mcm(6, M)). En D = 4 el conjunto de formas que ajustan depende solo de T: 23 formas (las de R251) para T = 6, 51 para T = 12, y las 23 están entre las 51 | comprobado por código (exacto) |
| R362 | Para 6A, la red propia −1 de g³ tiene signatura (8, 2r), con r = número de planos con ángulo 1/6 o 1/2. Si r es impar (exactamente M = 2N_b), Nikulin obliga a δ = 1: λ·g³λ es impar para algún λ y el levantamiento de g a la teoría de la red tiene orden 12. Junto con g⁶ = (−1)^F, el elemento g⁶ es «(−1)^F × signo de red», el tipo AGMV/Dixon–Harvey. Esos 10 giros quedan fuera de las comprobaciones de core_nine: abiertos | comprobado por código + literatura (Nikulin 1979, red 2-elemental) |
| R363 | Redes 6A explícitas sin raíces (biblioteca de core_nine) que pasan las comprobaciones (par autodual, isometría, polinomio característico, niveles con momentos y vacío en todos los sectores) para los 9 giros de orden T = 6: los 9 en D = 3 y en D = 4, y los 5 de uno o dos planos en D = 5 y en D = 6. En D = 7 no hay ninguna en la biblioteca para (1/3, 0, 0), aunque el filtro no la excluye (abierto); en D = 8 la excluye el empaquetamiento de B2 | comprobado por código (exacto) |
| R364 | L sin supersimetría (censo de core-10 sin exigir suma 0): 6 espectros orientados en D = 4 y (1/6, 1/3) en D = 6. Con M = N_b quedan exactamente (1/6, 1/6, 1/3), (1/6, 1/3, 1/2) y (1/6, 1/3, 5/6), los tres con N = 1 (las clases de Z6-I y Z6-II). T sigue dando solo Z6-II. «L + mismo orden en bosones y fermiones ⇒ N = 1 y D = 4» | comprobado por código (exacto) + aritmética |
| R398 | Veredicto: sin supersimetría, la consistencia no fija D = 4 para 6A (D = 3…6, igual que antes). D = 4 lo fijan «los tres planos girados» o L con el mismo orden en bosones y fermiones, y esta última condición devuelve N = 1. Señales evidentes de taquión en los tres modelos N = 0 de orden 6 | deducción a partir de R360–R364; taquiones: señal sin calcular |

## 1. Lo básico

**Giro derecho y supersimetría.** En la cuerda heterótica en el cono de luz, los 8 fermiones
derechos se pueden escribir como 4 bosones, y sus estados son los pesos de SO(8): la clase
vectorial (r entero con suma impar; da los bosones del espacio-tiempo tras la GSO) y una clase
espinorial (r ∈ (±½)⁴ con un número par de signos menos; da los fermiones). Un giro que rota los
tres planos internos por ángulos v = (v₁, v₂, v₃) actúa sobre un estado de peso r con la fase
e^{2πi r·(0, v)}. Una supercarga es un peso espinorial s; sobrevive si s·(0, v) es entero.
Ejemplo: Z6-II, v = (1/6, 1/3, −1/2), con s = (½, ½, ½, ½): s·v = (1/6 + 1/3 − 1/2)/2 = 0, así
que sobrevive (N = 1). Con v = (1/2, 1/2, 1/3) ninguna combinación de signos da un entero:
±1/4 ± 1/4 ± 1/6 nunca es entero (N = 0). La función que cuenta esto es
`core_ten.supercharges`; aquí Q es el número de supercargas reales (de 16) y, en D = 4,
N = Q/4.

**Orden sobre bosones y sobre fermiones.** Si los ángulos son múltiplos de 1/6, el giro tiene
orden N_b = 6 (o 3, o 2) sobre los bosones. Sobre los espinores, g^{N_b} da la fase
e^{2πi s·(N_b v)}. N_b v tiene coordenadas enteras, y la fase es (−1)^{suma de N_b v}. Para
N_b = 6, la suma de 6v es n₁ + n₂ + n₃, con nⱼ = 6vⱼ. Si es impar, g⁶ = (−1)^F. Ejemplo: v =
(1/2, 1/6, 1/6) da n = (3, 1, 1), suma 5, impar. Cambiar un vⱼ por vⱼ − 1 (el mismo giro de los
bosones) suma 6 y no cambia la paridad. Así que es una propiedad del giro: su orden sobre
espinores es M = 12. Para N_b impar (orden 3) siempre se puede elegir el levantamiento con
M = N_b (`lift`). Con supersimetría, n₁ ± n₂ ± n₃ ≡ 0 (mod 6) obliga a que la suma sea par, y por
eso esto no aparecía antes.

**Ajuste de niveles.** Es la condición de consistencia básica de la cuerda cerrada: en cada
sector torcido por g^k, la energía del vacío izquierdo (la de los 24 bosones girados) y las
energías derechas tienen que diferir en un múltiplo de 1/n_k, donde n_k es el orden de g^k.
La energía izquierda es E_L(k) = −(1/24) Σ_d m_d · mcd(d, k)²/d. Ejemplo para 6A y k = 1:
−(1/24)(2/1 + 2/2 + 2/3 + 2/6) = −(1/24)·4 = −1/6. Las energías derechas son
E_R = −1/2 + Σⱼ wⱼ(1 − wⱼ)/2 + (r + kv)²/2, con wⱼ = kvⱼ mod 1. Aquí el grupo del orbifold tiene
orden T = mcm(orden izquierdo, M), y hay que revisar todos los sectores k = 1, …, T − 1, también
los k ≥ 6 cuando M = 12. Allí la GSO derecha está invertida, porque el desplazamiento kv tiene
suma impar. Esto es `level_matches`. La GSO (la relación espín–estadística) no se impone aparte:
es la de la teoría madre, y el orbifold la conserva.

## 2. R360: los 19 giros

Representantes (un ángulo por plano, de 0 a 1/2, porque cambiar el signo de un plano es una
reflexión), con al menos un plano girado:

| v | N_b | M | Q | N (4D) | D máx. |
|---|---|---|---|---|---|
| (1/6, 0, 0) | 6 | 12 | 0 | 0 | 8 |
| (1/3, 0, 0) | 3 | 3 | 0 | 0 | 8 |
| (1/2, 0, 0) | 2 | 4 | 0 | 0 | 8 |
| (1/6, 1/6, 0) = giro del T⁴ | 6 | 6 | 8 | 2 | 6 |
| (1/3, 1/6, 0) | 6 | 12 | 0 | 0 | 6 |
| (1/2, 1/6, 0) | 6 | 6 | 0 | 0 | 6 |
| (1/3, 1/3, 0) = T⁴/Z3 | 3 | 3 | 8 | 2 | 6 |
| (1/2, 1/3, 0) | 6 | 12 | 0 | 0 | 6 |
| (1/2, 1/2, 0) = T⁴/Z2 | 2 | 2 | 8 | 2 | 6 |
| (1/6, 1/6, 1/6) | 6 | 12 | 0 | 0 | 4 |
| (1/3, 1/6, 1/6) = Z6-I | 6 | 6 | 4 | 1 | 4 |
| (1/2, 1/6, 1/6) | 6 | 12 | 0 | 0 | 4 |
| (1/3, 1/3, 1/6) | 6 | 12 | 0 | 0 | 4 |
| (1/2, 1/3, 1/6) = Z6-II | 6 | 6 | 4 | 1 | 4 |
| (1/2, 1/2, 1/6) | 6 | 12 | 0 | 0 | 4 |
| (1/3, 1/3, 1/3) = Z3 | 3 | 3 | 4 | 1 | 4 |
| (1/2, 1/3, 1/3) | 6 | 12 | 0 | 0 | 4 |
| (1/2, 1/2, 1/3) | 6 | 6 | 0 | 0 | 4 |
| (1/2, 1/2, 1/2) | 2 | 4 | 0 | 0 | 4 |

«D máx.» es 10 − 2·(planos girados): el lado derecho tiene 10 − D direcciones internas. El lado
izquierdo de 6A deja fijas a₁ = 8 direcciones (la multiplicidad del autovalor 1:
2 + 2 + 2 + 2), así que permite D − 2 ≤ 8. Los modelos con M = 12 tienen Q = 0 en el sector sin
torcer, porque g⁶ = (−1)^F elimina todos los fermiones sin torcer. No calculamos si aparecen
gravitinos en los sectores torcidos: *idea por comprobar*. Para los N = 0 con M = N_b
((1/3, 0, 0), (1/2, 1/6, 0) y (1/2, 1/2, 1/3)) el recuento es completo en el sector sin torcer.

Confianza: **comprobado por código** (`test_r360_twist_table`).

## 3. R361: el ajuste de niveles del vacío solo ve el orden del grupo

Con el bucle sobre todos los sectores del grupo, **6A ajusta niveles con los 19 giros**. En
D = 4 el censo completo de formas izquierdas de orden 6 (multiplicidades a₁ + a₂ + 2a₃ + 2a₆ = 24,
a₁ ≥ 2) da:

* 23 formas, exactamente las de R251, para los 9 giros con T = 6. Están los SUSY (T⁴, Z6-I,
  Z6-II, Z3, T⁴/Z3, T⁴/Z2) y los N = 0 (1/3, 0, 0), (1/2, 1/6, 0) y (1/2, 1/2, 1/3);
* 51 formas, que contienen a las 23, para los 10 giros con T = 12.

Así que, sin supersimetría, esta condición ya no elige ángulos. Lo que separa los modelos es la
existencia de la red. (Nota de método: una primera versión del código recorría solo los M − 1
sectores del lado derecho, y parecía excluir los giros de orden 2 y 3. Era un error. El orden
correcto es el del grupo entero, T.)

Confianza: **comprobado por código** (`test_r361_vacuum_level_matching_sees_only_the_group_order`).

## 4. R362: cuando g⁶ = (−1)^F, la red también dobla el orden

Llamamos h = g³, una involución de la red par autodual Γ^{26−D,10−D}. Su red propia −1, Γ⁻, es
**2-elemental**: su grupo discriminante es (ℤ/2)^a. Hay una cuenta sencilla: para λ ∈ Γ,
λ·hλ = λ² − 2(λ₋)², donde λ₋ es la proyección sobre Γ⁻, que recorre todo (Γ⁻)*. Como λ² es par,
λ·hλ es par para todo λ si y solo si (λ₋)² es entero para todo λ₋ ∈ (Γ⁻)*. En la notación de
Nikulin, eso es δ = 0. Y una red par 2-elemental con δ = 0 tiene signatura ≡ 0 (mod 4)
(Nikulin, *Integral symmetric bilinear forms*, 1979; literatura, no releída).

Para 6A, la signatura de Γ⁻ es (8, 2r). El 8 sale de a₂ + 2a₆ = 4 + 4 por la izquierda. El 2r
sale de los planos derechos que h invierte, los de ángulo 1/6 o 1/2 (3·1/6 = 1/2 y 3·1/2 = 3/2).
Si r es impar, 8 − 2r ≡ 2 (mod 4), así que δ = 1 y λ·g³λ es impar para algún λ: el
levantamiento de g a la teoría de la red tiene orden 12 (el «doblado de orden» de las
simetrías de red). Y r impar es **exactamente** la condición M = 12 de R360. Las dos
duplicaciones coinciden. El elemento g⁶ del orbifold es entonces (−1)^F por el signo de red
(−1)^{λ·g³λ}, del mismo tipo que el que lleva de E8 × E8 a SO(16) × SO(16).

Comprobado en una red: en la primera red de la biblioteca para (1/2, 1/6, 1/6), el vacío ajusta
niveles en los 11 sectores, pero `even_power` (λ·g³λ par) falla. Las 15 primeras redes de la
biblioteca para (1/2, 1/6, 1/6) y para (1/3, 1/6, 0) fallan exactamente en `even_power` y en la
condición de momentos (calculada con órdenes 6). Esa condición no es la correcta para un grupo de
orden 12 con desplazamiento de red en el sector g⁶. Ese análisis, con los cosets desplazados y los
órdenes 12, **no está hecho**: los 10 giros con M = 12 quedan **abiertos**, ni construidos ni
excluidos.

Confianza: **comprobado por código** (`test_r362_lift_order_doubles_with_the_spinor_order`, y
`test_r362_doubled_lift_in_a_library_lattice` con `STRINGS4D_SLOW=1`) + **literatura** (Nikulin).

## 5. R363: modelos 6A explícitos sin supersimetría

`realize_six_a` usa la biblioteca de bloques de core_nine (los bloques rígidos sin raíces) con
las signaturas que pide cada giro: B1 (a₁ − (D − 2), 10 − D − 2·planos), B2 (a₂, 2·#½),
B3 (2a₃, 2·#⅓) y B6 (2a₆, 2·#⅙). `lattice_checks` aplica las comprobaciones de
`core_nine.model_checks`, con el ajuste del vacío rehecho en todos los sectores del grupo.

| giro | N (4D) | D = 3 | D = 4 | D = 5 | D = 6 |
|---|---|---|---|---|---|
| (1/3, 0, 0) | 0 | sí | **sí** | sí | sí |
| (1/2, 1/6, 0) | 0 | sí | **sí** | sí | sí |
| (1/2, 1/2, 1/3) | 0 | sí | **sí** | — | — |
| (1/6, 1/6, 0) | 2 | sí | sí | sí | sí |
| (1/3, 1/3, 0) | 2 | sí | sí | sí | sí |
| (1/2, 1/2, 0) | 2 | sí | sí | sí | sí |
| (1/3, 1/6, 1/6) = Z6-I | 1 | sí | sí | — | — |
| (1/2, 1/3, 1/6) = Z6-II | 1 | sí | sí | — | — |
| (1/3, 1/3, 1/3) = Z3 | 1 | sí | sí | — | — |

(«—»: el giro no cabe, porque gira tres planos.) Las elecciones de bloques de D = 4 y D = 6
están en `REALIZED_SIX_A`, y cada una se reconstruye con `core_nine.build`. Las de D = 3 y D = 5
salen de `realize_six_a` en pocos segundos (la de D = 3 para (1/6, 1/6, 0) tarda un minuto). Un
ejemplo sin supersimetría en D = 4, (1/2, 1/2, 1/3): B1 = A2(2) ⊕ D4(3), B2 = D4 ⊕ D4(−1),
B3 = A2³ ⊕ A2(−1) ⊕ A2(2) y B6 = D4.

**D > 6.** Solo pueden girar un plano: (1/6, 0, 0) (M = 12, abierto), (1/3, 0, 0) y (1/2, 0, 0)
(T = 12, abierto). Para (1/3, 0, 0), D = 8 lo excluye el empaquetamiento: B2 sería rígido de
rango 4 con determinante ≤ 36, y no cabe una red sin raíces (Hermite: (4)·36 < 4⁴). D = 7 no la
excluye el filtro, pero la biblioteca no tiene ninguna combinación: **abierto**.

**Qué significa.** El modelo 6A sin supersimetría existe, al menos como red con giro consistente,
en las mismas dimensiones que con supersimetría: D = 3, 4, 5 y 6. «Sin raíces» se mantiene como
en el programa 6A: los bloques puramente izquierdos no tienen vectores de norma 2. Es una
elección de la línea de trabajo, no una condición de consistencia.

Confianza: **comprobado por código** (`test_r363_explicit_n0_lattices` comprueba los cinco N = 0
de D = 4 y D = 6).

## 6. R364: la condición L sin supersimetría devuelve la supersimetría

En core-10 (R304), L («a vive en un plano y b en otro, y cada uno se transforma como su propio
plano») obligaba a tener planos de ángulos 1/6 y 1/3. Después, *la supersimetría* elegía el
tercero: 1/2. Aquí repetimos el censo de core-10 (los 3⁹ levantamientos en el punto de Gepner)
**sin** exigir que la suma sea 0:

| espectro orientado | levantamientos con L | M | Q |
|---|---|---|---|
| (1/6, 1/3) (D = 6) | 54 | 12 | 0 |
| (0, 1/6, 1/3) | 1350 | 12 | 0 |
| (1/6, 1/6, 1/3) | 2430 | **6** | **4** |
| (1/6, 1/3, 1/3) | 2592 | 12 | 0 |
| (1/6, 1/3, 1/2) = Z6-II | 1458 | **6** | **4** |
| (1/6, 1/3, 2/3) | 1458 | 12 | 0 |
| (1/6, 1/3, 5/6) | 1458 | **6** | **4** |

**La aritmética.** Con planos 1/6 y 1/3, n₁ + n₂ = 1 + 2 = 3 es impar. Para M = 6 (g⁶ = 1 también
sobre los fermiones) hace falta un tercer plano con n₃ impar: n₃ ∈ {1, 3, 5}. En los tres casos
hay signos con ±1 ± 2 ± n₃ ≡ 0 (mod 6): 1 + 1 − 2 = 0, 1 + 2 + 3 = 6 y 1 − 2 − 5 = −6. Así que
**hay supersimetría sin haberla pedido**. Y el tercer plano obliga a D = 4. Los tres son las
clases de Z6-I (orientado (1/6, 1/6, 1/3)) y Z6-II. T («el espectro de ángulos es exactamente
1/6, 1/3, 1/2») sigue eligiendo solo Z6-II, porque es una condición sobre los ángulos y no usa la
supersimetría.

Salvedad heredada de core-12 (R315): L depende del marco de Gepner, y T es lo que depende del
modelo. Además, «mismo orden sobre bosones y fermiones» es una condición natural (el giro levanta
a Spin con el mismo orden), pero **no** es de consistencia si los modelos con M = 12 resultan
consistentes (R362, abierto). Si lo son, L sin supersimetría también admite modelos N = 0 en
D = 4 y en D = 6.

Confianza: **comprobado por código** (`test_r364_l_without_susy`) + **aritmética elemental**.

## 7. R398: veredicto y taquiones

**¿Sigue dando D = 4 el patrón 6A?** No por consistencia sola. Con la supersimetría o sin ella,
6A tiene modelos explícitos en D = 3, 4, 5 y 6. Quitar la supersimetría añade modelos (tres N = 0
de orden 6 en D = 4, y los diez de tipo (−1)^F abiertos), pero no abre dimensiones mayores entre
los que sabemos comprobar. D = 4 sale de cualquiera de estas condiciones:

* **«Girar los tres planos»** (sin toro plano que sobre). Deja en D ≤ 4 cuatro giros de orden 6
  con red: Z3, Z6-I, Z6-II (N = 1) y **(1/2, 1/2, 1/3) (N = 0)**. Este último es el único modelo
  de tres planos sin supersimetría y sin (−1)^F en el grupo.
* **L con el mismo orden en bosones y fermiones**, que da N = 1 sin pedirla (R364).
* **T**, que da Z6-II.

Así que D = 4 **no es menos natural que antes**: las mismas tres vías llevan a D = 4. Lo que
cambia es el estatus de N = 1, que pasa de *hipótesis* a *consecuencia* de L + orden.

**Señales de taquión** (`tachyon_flags`; *señal, no cálculo*). En un sector k, si el lado derecho
tiene un estado permitido por la GSO con E_R < 0 y el vacío izquierdo tiene E_L ≤ E_R, puede
haber un taquión. El caso evidente es E_L = E_R (el propio vacío ajusta):

| giro (N = 0, T = 6) | sectores con E_L = E_R < 0 |
|---|---|
| (1/3, 0, 0) | k = 2 (E = −1/3) |
| (1/2, 1/6, 0) | k = 1, 5 (−1/6) y k = 2, 4 (−1/3) |
| (1/2, 1/2, 1/3) | k = 2, 4 (−1/3) |

Que sobrevivan depende de la proyección y de la degeneración de los puntos fijos: lo calcula el
agente hermano. Los giros SUSY no dan ninguna señal. Para M = 12, los sectores k múltiplos de 6
(g^k = (−1)^F) no tienen taquión: los bosones no están girados, y la diferencia E_L − E_R del
vacío NS es 1/2 mod 1. En los demás sectores, las señales con E_L < E_R necesitan momentos u
osciladores: no son evidentes.

## 8. Qué queda abierto

1. Los 10 giros con g⁶ = (−1)^F: rehacer la condición de momentos con órdenes 12 y el coset
   desplazado por δ (R362), y construir o excluir. Si existen, son los candidatos naturales a
   modelos sin taquiones del tipo SO(16) × SO(16).
2. Gravitinos en sectores torcidos para los modelos con M = 12 (¿N = 0 de verdad?).
3. D = 7 para (1/3, 0, 0) (fuera de la biblioteca).
4. Espectro, quiralidad y taquiones de 6A × (1/2, 1/2, 1/3), el único modelo de tres planos sin
   supersimetría y sin (−1)^F.

## Referencias

* L. Álvarez-Gaumé, P. Ginsparg, G. Moore, C. Vafa, *An O(16) × O(16) heterotic string*, Phys.
  Lett. B171 (1986) 155.
* L. J. Dixon, J. A. Harvey, *String theories in ten dimensions without spacetime
  supersymmetry*, Nucl. Phys. B274 (1986) 93.
* V. V. Nikulin, *Integral symmetric bilinear forms and some of their applications*, Math. USSR
  Izv. 14 (1980) 103 (signatura de las redes 2-elementales con δ = 0; no releído).
