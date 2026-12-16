# R345–R348 · 6A × Z6-I frente a 6A × Z6-II: espectros, grupo gauge y quiralidad

Registros R345–R348. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-12.md](core-12.md) (R315–R319, el espectro de 6A × Z6-II) y la segunda parte de
[core-13.md](core-13.md) (R340–R343, donde apareció el modelo 6A × Z6-I). Solo usamos los primos
2 y 3. Código: [`src/strings4d/core_sixteen.py`](../src/strings4d/core_sixteen.py), que reutiliza
[`core_twelve.py`](../src/strings4d/core_twelve.py); pruebas:
[`tests/test_core_sixteen.py`](../tests/test_core_sixteen.py) (3 rápidas, unos 60 s; una lenta
con `STRINGS4D_SLOW=1`, unos 2 min).

## Respuesta corta

**La física sí distingue los dos modelos, pero nada de lo que hemos comprobado elige uno.** Son
teorías distintas, con otro grupo gauge y otro espectro. Ninguna condición de consistencia ni de
quiralidad que sepamos comprobar descarta Z6-I ni obliga a Z6-II.

1. **Z6-I tiene un SU(3) en todo punto** (R345, R346). En Z6-I el bloque B2 no lleva plano
   derecho: es puramente izquierdo, igual que B1. La red «rígida» R = Γ ∩ (B1 + B2) tiene
   12 raíces (un A2 + A2) que g intercambia. Por eso el grupo gauge en un punto genérico es
   **SU(3) × U(1)⁴** (dimensión 12), y no U(1)⁶ como en Z6-II. El SU(3) va a nivel 2 (es la
   diagonal de dos SU(3) de nivel 1), y eso cuadra con que aparezca un octete de materia.
2. **Espectro genérico de 6A × Z6-I** (R345, R346): 12 vectoriales y **174 quirales**
   (8 sin torcer, 32 de θ, 122 de θ² ⊕ θ⁴ y 12 de θ³). Bajo SU(3): **4 tripletes, 4
   antitripletes, un octete** y 134 singletes torcidos. Todos los estados con color tienen carga
   U(1)⁴ nula.
3. **Z6-I es vectorial en un punto genérico** (R345). Es la «idea por comprobar» de core-13, y
   queda **comprobada por código**: cada carga q aparece tantas veces como −q, Tr Q = 0, Tr QQQ = 0,
   y el índice neto de SU(3) es #3 − #3̄ = 0. **Familias netas: cero**, como en Z6-II.
4. **Z6-I no tiene punto de Gepner A2³** (R347). Los dos planos derechos de B6 nunca pueden ser
   a la vez toros SU(3)₁. La razón es un argumento módulo 2 exacto. Los puntos de máxima simetría
   que sí existen tienen un D4(−1) en B6 (un toro SO(8)₁) y un A2(−1) en B3. Encontramos dos
   clases:
   * **punto A**: sp(6)² ⊕ u(1)² (44 vectoriales, 350 quirales);
   * **punto B**: su(4) ⊕ sp(6) ⊕ sp(4) ⊕ su(2) ⊕ u(1)³ (52 vectoriales, 374 quirales).
5. **Comparación** (R348). Con lo que sabemos calcular, ningún criterio selecciona uno de los dos
   modelos:
   * los dos son vectoriales en un punto genérico;
   * «índice neto no nulo para un factor no abeliano» no puede cumplirse en un espectro sin
     anomalías si la materia de su(N) es N, N̄, adjunta o (en su(4)) el 6. Y los factores sp y
     su(2) no tienen representaciones complejas;
   * en los puntos realzados, el sector sin torcer es quiral en los dos modelos, pero los pesos
     de los sectores torcidos siguen abiertos.

   Lo que sí los distingue: el grupo genérico (SU(3) × U(1)⁴ frente a U(1)⁶), el número
   N_quirales − N_vectoriales en el punto genérico (162 frente a 190) y la existencia del punto
   A2³ (solo en Z6-II).

| Registro | Contenido | Confianza |
|---|---|---|
| R345 | 6A × Z6-I genérico: 174 quirales (8 + 32 + 122 + 12), vectorial bajo U(1)⁶, Tr Q = Tr QQQ = 0. Comprobaciones: Z(1, 0) y Z(5, 0) iguales al recuento directo, trazas independientes de la palabra, cocientes enteros, CPT | comprobado por código |
| R346 | La red rígida R (rango 10, det 3⁷) tiene raíces A2 + A2 que g intercambia. Gauge genérico su(3) ⊕ u(1)⁴ (dim 12); materia 4·3 + 4·3̄ + 8 + 134 singletes; índice SU(3) cero, anomalía cúbica cero | comprobado por código (nivel 2: argumento físico) |
| R347 | Sin punto A2(−1)³ en Z6-I (rango 2 módulo 2 de B6). Puntos con D4(−1) ⊕ A2(−1): Γ_L de det 12 con raíces A4³E6 (A) o A1³E6A11 (B); g0 = sp(6)² ⊕ u(1)² o su(4) ⊕ sp(6) ⊕ sp(4) ⊕ su(2) ⊕ u(1)³; 350 o 374 quirales; sin torcer quiral | comprobado por código + demostración (A2³) |
| R348 | Comparación con 6A × Z6-II: ningún criterio de quiralidad ni de consistencia comprobado elige uno; los dos son teorías distintas | deducción a partir de R317–R319 y R345–R347 |

## 1. Lo básico

**Los dos modelos.** En los dos, la red izquierda tiene la forma 6A = 1²2²3²6² y g es un giro de
orden 6 de una red par y autodual Γ^{22,6}. La red se parte en cuatro bloques según el autovalor
de g: B1 (g = 1), B2 (g = −1), B3 (g = ω = e^{2πi/3}) y B6 (g = ζ₆ = e^{2πi/6}). Lo que cambia es
dónde viven los tres planos derechos (las seis direcciones internas que se mueven a la derecha):

| bloque | Z6-II (signatura) | Z6-I (signatura) |
|---|---|---|
| B1 | (6, 0) rígido | (6, 0) rígido |
| B2 | (4, 2), plano de 1/2 | **(4, 0) rígido** |
| B3 | (8, 2), plano de 1/3 | (8, 2), plano de −1/3 |
| B6 | (4, 2), plano de 1/6 | (4, 4), **dos** planos de 1/6 |

«Rígido» quiere decir sin parte derecha. Un bloque rígido es puramente izquierdo en todo punto
del espacio de módulos, porque los módulos solo mueven los planos derechos. Los giros son
v = (1/6, 1/3, −1/2) para Z6-II y v = (1/6, 1/6, −1/3) para Z6-I. En los dos, la suma es 0, lo
que conserva una supersimetría de 4D (N = 1).

**Qué es un multiplete quiral y qué es «vectorial».** Cada multiplete quiral contiene un fermión
de Weyl izquierdo (helicidad −1/2). Si cada fermión de carga q tiene un compañero de carga −q, el
espectro es **vectorial**: los pares pueden ganar masa juntos y no queda ninguna familia neta. El
Modelo Estándar no es así: el doblete izquierdo (u, d)_L no tiene compañero con las cargas
opuestas. Que un espectro sea **quiral** es lo que hace falta para tener familias.

**El método** es el de core-12, sin cambios: las trazas Z(k, l) = Tr_{H_k} g^l q^{L₀} q̄^{L̄₀} se
separan por momento p (la carga) y por peso derecho r (la helicidad). Se obtienen con
transformaciones modulares, se proyectan con (1/6) Σ_l Z(k, l) y se comprueban con un recuento
directo. El código carga una segunda copia del módulo `core_twelve` y le pone los datos de Z6-I:
el vector V de los fermiones, los ángulos derechos, la elección de bloques y la lista de bloques
rígidos.

## 2. R345: el espectro de Z6-I en un punto genérico

**Lo nuevo respecto a Z6-II.** Como B2 es rígido, el sector θ² (y θ⁴), cuya red fija es
Γ ∩ (B1 + B2), tiene momentos sin masa **con componente en B2** en cualquier punto. Hay 60 en θ²
y 60 en θ⁴, todos con p²/2 = 1/3. g manda p = p₁ + p₂ a p₁ − p₂, así que van por pares y
sobrevive la mitad. Las trazas con mcd(k, l, 6) = 1 no los ven (g no los deja fijos); solo entran
en el recuento directo N₀. El código los añade a N₀ (`rigid_momenta`, `rigid_extra_n0`).

**Comprobaciones** (todas pasan): el recuento directo de θ y de θ⁵ coincide término a término con
Z(1, 0) y Z(5, 0); las trazas no dependen de la palabra de S y T; todos los cocientes de la
proyección son enteros; cada fermión de θ^k tiene su conjugado CPT en θ^{6−k}. Las degeneraciones
NSV son D = (1, 3, 2, 3, 1).

**Resultado** (un fermión izquierdo por multiplete quiral):

| sector | Z6-I | Z6-II (R317) |
|---|---|---|
| sin torcer (osciladores, neutros) | 8 = 2 + 2 + 4 | 10 = 2 + 4 + 4 |
| θ (con θ⁵) | 32 | 64 |
| θ² ⊕ θ⁴ | 122 | 90 |
| θ³ | 12 | 32 |
| **total quirales** | **174** | **196** |
| vectoriales | 12 (su(3) ⊕ u(1)⁴) | 6 (u(1)⁶) |

Los 8 sin torcer: los osciladores izquierdos de B6 con autovalor e^{2πi/6} (2) se emparejan con
cada uno de los dos fermiones de 1/6 (2 + 2), y los de B3 con autovalor e^{−2πi/3} (4) con el
fermión de −1/3.

**Vectorial.** El multiconjunto de cargas U(1)⁶ de los 166 fermiones torcidos es simétrico bajo
q → −q. Así Tr Q_a = 0 y Tr Q_aQ_bQ_c = 0 exactamente: no hay U(1) anómalo. Esto confirma, para
Z6-I, el argumento de core-12: la isometría −1 de la red conmuta con g y lleva cada fermión de
carga q a otro de carga −q con la misma helicidad.

Confianza: **comprobado por código** (`test_r345_*`). Las cargas son exactas; las trazas son de
coma flotante redondeadas a enteros (error < 10⁻⁸).

## 3. R346: el SU(3) de Z6-I

**De dónde sale.** La red rígida R = Γ ∩ (B1 + B2) tiene rango 10 y det 3⁷ = 2187. Ni B1 ni B2
tienen raíces (vectores de norma 2), pero R sí: 12 raíces **mixtas** p = p₁ + p₂, con una parte
en B1 y otra en B2. Forman dos copias de A2 (el sistema de raíces de SU(3)), y g las intercambia:
gp = p₁ − p₂ es ortogonal a p. En el sector sin torcer, cada par {p, gp} da una combinación
invariante, es decir, un bosón gauge. Son 6 bosones gauge más. El álgebra invariante (calculada
con el álgebra de corrientes, como en R318) es

> **su(3) ⊕ u(1)⁴**, dimensión 12, rango 6.

La subálgebra de Cartan de su(3) está dentro de B1. Las raíces de la diagonal son las partes p₁,
de norma 1 (la mitad de la norma 2 de p). Es la diagonal de su(3) ⊕ su(3) de nivel 1, así que
**el nivel es 2**. Esto es **argumento físico** (la regla estándar de la inclusión diagonal), y
cuadra con el espectro: con nivel 1 no puede haber un octete sin masa, y aquí aparece uno. Con
nivel 2, las representaciones permitidas son 1, 3, 3̄, 6, 6̄ y 8.

**Este SU(3) está protegido en el espacio de módulos de Narain**: vive en la parte rígida, que no
tiene módulos. Lo podrían romper valores esperados de campos torcidos con carga (direcciones
planas), y eso no lo hemos estudiado.

**La materia bajo SU(3) × U(1)⁴.** Proyectamos las cargas U(1)⁶ sobre la subálgebra de Cartan de
su(3) (índices de Dynkin) y sobre su complemento (las cargas U(1)⁴). Después descomponemos cada
conjunto de pesos en representaciones irreducibles, quitando pesos máximos. La descomposición sale
exacta, y eso es una comprobación del realce:

| sector | con color | singletes |
|---|---|---|
| θ | 3 + 3̄ | 26 |
| θ² ⊕ θ⁴ | 3·3 + 3·3̄ | 104 |
| θ³ | 8 | 4 |

Todos los estados con color tienen carga U(1)⁴ nula. El índice neto es #3 − #3̄ = 4 − 4 = 0, y la
anomalía cúbica de SU(3), Σ A(R) = 4 − 4 + 0 = 0.

**Para jugar con la idea** (idea por comprobar): bajo el color solo, el Modelo Estándar también
es vectorial. Por familia tiene dos tripletes (u_L, d_L) y dos antitripletes (u^c, d^c). El
contenido 4·3 + 4·3̄ es el de dos familias de quarks vistas solo por el color, más un octete
(como el de un gluino). Lo que falta para parecerse al Modelo Estándar es un SU(2) × U(1) bajo el
que los tripletes sean quirales. Aquí no lo hay: el U(1)⁴ no ve el color. También es curioso que
el θ² dé exactamente 3 tripletes, y que su degeneración NSV sea D₂ = 3. No sabemos si es algo más
que una coincidencia.

Confianza: **comprobado por código** (`test_r346_*`) para el álgebra (numérica, tolerancia
10⁻⁶ sobre un álgebra exacta), la descomposición y el índice. El nivel 2 es **argumento físico**.

## 4. R347: Z6-I no tiene punto de Gepner A2³

En Z6-II, el «punto de Gepner» es aquel en que cada plano derecho está generado por un A2(−1):
seis vectores de norma −2 que dan las corrientes SU(3)₁ de un toro hexagonal (R318). En Z6-I, los
dos planos de B6 tendrían que ser dos A2(−1) ortogonales dentro de B6. **No puede ser.** La
razón, paso a paso:

1. La saturación Γ ∩ (B6 ⊗ ℚ) es el propio bloque A2(−2)² ⊕ D4: los dos tienen det 576.
2. La matriz de Gram G de ese bloque, reducida módulo 2, tiene rango 2: la parte A2(−2)² es par
   entera, y D4 módulo 2 tiene rango 2.
3. Una subred N con coordenadas M tiene Gram M G Mᵀ, y su rango módulo 2 es ≤ 2.
4. Pero A2(−1)² tiene det 9, impar, así que su Gram tiene rango 4 módulo 2. Contradicción.

Esto vale para cualquier subred de det impar y rango > 2. Lo comprobamos también con una búsqueda:
entre 21600 vectores u con u² = −2 y u·ug = −1 no hay dos ortogonales.

**Lo que sí existe.** Un D4(−1) (det 4, par, así que el argumento no lo excluye), estable bajo g,
dentro de B6. Es el toro T⁴ en el punto SO(8)₁. Con el A2(−1) de B3 da un punto de simetría
ampliada. Encontramos 5616 planos D4(−1) distintos (con vectores de mayorante ≤ 16). En una
muestra de 8 salen **dos clases** de red izquierda Γ_L (rango 22, det 12):

| punto | raíces de Γ_L | g0 (gauge) | vectoriales | quirales (sin torcer + θ… + θ³ extra) |
|---|---|---|---|---|
| A | A4³ + E6 | sp(6)² ⊕ u(1)² | 44 | 76 + 166 + 108 = **350** |
| B | A1³ + E6 + A11 | su(4) ⊕ sp(6) ⊕ sp(4) ⊕ su(2) ⊕ u(1)³ | 52 | 100 + 166 + 108 = **374** |
| Z6-II Gepner (R318) | E6 + D7 + E7 | su(4)² ⊕ sp(6) ⊕ sp(4) ⊕ su(2)² ⊕ u(1)⁵ | 72 | 136 + 186 + 112 = **434** |

En los dos puntos de Z6-I, θ² y θ⁴ no ganan nada (su red fija ya es rígida), y θ³ gana
108 quirales. El sector sin torcer **no es autoconjugado** bajo g0: es quiral, como en Z6-II. La
paridad cuadra: al ir al punto genérico, 32 (A) o 40 (B) vectoriales se comen otros tantos
quirales, y lo que sobra es par.

Confianza: el argumento módulo 2 es una **demostración** comprobada por código (`b6_has_no_a2_pair`);
los D4(−1) y las raíces son **exactos**; las álgebras g0, **comprobadas por código** (numéricas,
prueba lenta). Que no haya más clases de puntos D4 es una muestra, no un censo.

## 5. R348: ¿elige algo entre Z6-I y Z6-II?

**Criterios probados:**

* **Consistencia** (ajuste de niveles, NSV enteras, λ·g³λ par, anomalías U(1)): los dos la
  cumplen (R341, R317, R345).
* **Quiralidad en un punto genérico:** los dos son vectoriales. No elige.
* **«Índice neto no nulo para un factor no abeliano».** Tal como está formulado, no puede
  seleccionar. Para su(N) con materia en N, N̄, adjunta (A = 0) o el 6 de su(4) (A = 0), la
  cancelación de la anomalía cúbica pide Σ A(R) = #N − #N̄ = 0. Los factores sp(2n) y su(2) no
  tienen representaciones complejas: su índice es cero siempre. En el Modelo Estándar pasa lo
  mismo con el color (#3 = #3̄ por familia). La quiralidad está en cómo se combinan los factores:
  (3, 2)_{1/6} está y (3̄, 2)_{−1/6} no. El criterio útil es **«el espectro no es autoconjugado
  bajo el grupo completo»**.
* **Ese criterio en los puntos realzados:** el sector sin torcer no es autoconjugado en los dos
  modelos (R319 y R347). Decidir si el espectro completo es quiral pide los pesos de los sectores
  torcidos bajo g0. No lo sabemos hacer con este método, ni para Z6-I ni para Z6-II (lo intenta
  la línea core-14 para Z6-II, con la forma «red + desplazamiento»).

**Qué distingue a los dos (protegido o casi):**

1. El grupo gauge genérico: SU(3)₂ × U(1)⁴ en Z6-I, U(1)⁶ en Z6-II. Está protegido en el espacio
   de módulos de Narain, porque sale de la parte rígida.
2. N_quirales − N_vectoriales en un punto genérico: 162 en Z6-I y 190 en Z6-II. Al romper el
   grupo por Higgs, cada vectorial que gana masa se come un quiral, y los demás quirales ganan
   masa a pares. Así, este número solo cambia en cantidades pares. Los dos son pares, así que la
   paridad no los separa, pero el valor sí (no se puede pasar de uno a otro dentro del espacio de
   módulos de Narain).
3. El punto A2³ existe solo en Z6-II. En Z6-I, el máximo con raíces en B6 es SO(8).
4. Las degeneraciones NSV: (1, 3, 2, 3, 1) frente a (2, 3, 8, 3, 2).

**Conclusión:** la física distingue los dos modelos (son teorías distintas). Pero ningún criterio
de consistencia o de quiralidad que hayamos comprobado elige uno. **Z6-II sigue sin estar
derivado** (R343). Si se pidiera «un factor no abeliano en todo el espacio de módulos», saldría
Z6-I. Ese criterio no tiene base física que conozcamos, así que solo lo anotamos.

Confianza: **deducción** a partir de R317–R319 y R345–R347. La afirmación sobre las anomalías
cúbicas de su(N) es **literatura** (cancelación de anomalías gauge en 4D; por ejemplo Weinberg,
*The Quantum Theory of Fields*, vol. II, §22.4).

## 6. Qué es conocido y qué es nuestro

**Conocido (literatura):**

* la prescripción de Vafa y las degeneraciones NSV (Vafa, Nucl. Phys. B273 (1986) 592; Narain,
  Sarmadi y Vafa, Nucl. Phys. B288 (1987) 551; no releídos);
* que una inclusión diagonal su(N)₁ ⊕ su(N)₁ → su(N) tiene nivel 2, y las representaciones
  integrables de su(3)₂ (Di Francesco, Mathieu y Sénéchal, *Conformal Field Theory*, cap. 14 y 17);
* la anomalía cúbica A(R) de su(N), y que sp y su(2) no tienen representaciones complejas.

**Nuestro** (sin búsqueda en la literatura): los espectros de 6A × Z6-I, el SU(3) de la red
rígida, la obstrucción módulo 2 al punto A2³ y los puntos D4.

## 7. Lo que no está hecho

* Los pesos de los sectores torcidos bajo g0 en los puntos realzados (A, B y el de Z6-II). Sin
  ellos no se puede decir si el espectro completo es quiral allí.
* Un censo completo de las clases de puntos D4(−1) (solo hemos muestreado 8 de 5616).
* Direcciones planas que rompan el SU(3)₂ de Z6-I.
* Comprobar el nivel 2 con el producto de operadores de las corrientes.

## Siguiente paso

1. Forma de Kac (red + desplazamiento) de σ en los puntos A y B de Z6-I, con la misma
   herramienta que core-14 prepara para Z6-II, para obtener los pesos torcidos y decidir la
   quiralidad. El punto B tiene un su(4), que puede llevar quiralidad combinada con sp(4) y u(1)³.
2. Buscar un criterio físico que distinga «SU(3) en todo punto» (Z6-I) de «U(1)⁶ genérico»
   (Z6-II) y que no sea una hipótesis escondida.

## Referencias

* C. Vafa, Nucl. Phys. B273 (1986) 592; K. S. Narain, M. H. Sarmadi y C. Vafa, Nucl. Phys. B288
  (1987) 551 (no releídos).
* P. Di Francesco, P. Mathieu y D. Sénéchal, *Conformal Field Theory*, Springer 1997, cap. 14
  y 17.
* S. Weinberg, *The Quantum Theory of Fields*, vol. II, §22.4.
* Para R302, R315–R319 y R340–R343: [core-9.md](core-9.md), [core-12.md](core-12.md),
  [core-13.md](core-13.md).
