**Qué se ha construido:** el tirón entre dos trozos de materia lenta y pesada con gravitón y dilatón a la vez, en las cuerdas de esta línea, llevado hasta el titanio y el platino. Y dos puntos nuevos de la cuerda M64 en los que sobrevive una fuerza oculta.
**Qué elección cambia:** el punto guardado de M64 (cuerda 17 de `build-onetop`) no puede ser nuestro universo tal como está: no le queda ninguna fuerza oculta, su dilatón no tiene de dónde sacar masa y la caída de los cuerpos lo excluye por un factor 10¹¹. A toda cuerda de trabajo se le pide desde ahora una fuerza oculta que se haga fuerte, o rotura de la supersimetría, y que ningún campo encendido quede suelto.
**Qué es nuevo y qué es comprobación:** nuevos aquí, la condición sobre M64, los puntos que conservan SU(4), el tirón de sus tres tamaños sueltos y la masa mínima leída a la intensidad verdadera (17 a 21 meV, no 5). Conocidos: que el dilatón tira de la materia, que sin masa está excluido y que tiende a escaparse. No se predice ninguna señal nueva alcanzable.

# build-partner: el compañero de la gravedad

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17327 a R17338, solo propuestas. Un autor, un programa, sin lector. Programa: [build_partner.py](../scripts/build_partner.py). Salida: [build_partner.txt](../data/build_partner.txt). Puntos de M64: [build_partner_m64.json](../data/build_partner_m64.json).

## 1. La página corta

**La pregunta.** En estas cuerdas la gravedad no viene sola. Trae un compañero sin giro, el dilatón, cuyo valor fija la intensidad g de todas las fuerzas. ¿Cuánto tira de la materia corriente, y qué dicen los experimentos?

**Paso 1. Cuántos compañeros hay.** Una partícula neutra sin masa junta una vibración izquierda y una derecha.

- En las cuerdas que giran solo a la derecha quedan dos escalares neutros: dilatón y axión.
- En la cuerda Z₃ de los libros, que gira igual en los dos lados, quedan veinte: esos dos y 18 más, 9 tamaños o formas y 9 ángulos.

*La huella del giro solo a la derecha es un único compañero que tira de la materia quieta.* El axión no tira a primer orden. La cuenta ya estaba en `core-sizes` (R12201).

**Paso 2. La regla del tirón.** Si el dilatón cambia un poco, cambia g, y con ella la masa de cada cuerpo. Llamo

  α = tanto por ciento que cambia la masa cuando g cambia un 1 %.

La fuerza entre dos cuerpos es la gravedad multiplicada por 1 + α × α′.

**Paso 3. De una cuerda pesada a un protón.**

1. *Una cuerda pesada.* Su masa es proporcional a g: α = 1. El dilatón tira tanto como el gravitón: 1 + 1 = 2.
2. *Un electrón.* Su masa es g por el valor del Higgs. Si ese valor sigue a la escala de la cuerda, α = 1 + 1 = 2. Cada campo encendido que haga falta para su masa suma otro 1.
3. *Un protón.* Su masa sale de la escala donde el color se hace fuerte, y esa escala depende de g en un exponente. Sea X la inversa de la intensidad del color en la escala de la cuerda. Entonces α ≈ 1 + 4πX/9.
   - M56, X = 19,5: **27**. M64, X = 24: **33**. Solo con las partículas conocidas, X = 49: **67**.

El dilatón empuja un protón contra otro entre **700 y 4400 veces** más fuerte que la gravedad.

**Paso 4. Titanio y platino.** Casi todo el α es común a los dos, porque los dos son protones y neutrones. Se distinguen en la pequeña parte de su masa que viene de los quarks y de la electricidad: α(Ti) − α(Pt) = 0,08 a 0,19.

**Paso 5. Los datos, si el dilatón no pesa.**

| Medida | Lo que saldría | Lo medido | Exceso |
|---|---|---|---|
| MICROSCOPE: diferencia de caída de Ti y Pt | 3 × 10⁻³ | menos de 7 × 10⁻¹⁵ | **4 × 10¹¹ veces** |
| Cassini: retraso de la radio junto al Sol, γ − 1 | −2,00 | (2,1 ± 2,3) × 10⁻⁵ | **3 × 10⁴ veces** |

En ese mundo el Sol atraería a los planetas cientos o miles de veces más que a la luz.

**Paso 6. Cuánto tiene que pesar.** Una partícula pesada solo tira de cerca. La balanza de torsión de 2020 no ve fuerzas de esa intensidad más allá de 9,6 a 11,9 micrómetros. Eso pide **al menos 17 a 21 meV**, unos 25 millones de veces menos que un electrón. *Es poco: el problema no es el número, es que algo tiene que dárselo.*

**Paso 7. Quién se lo da.** No tener masa es la regla mientras la supersimetría esté entera. Hay dos salidas, y ninguna lo deja quieto (sección 5):

- Sin supercompañeras, un lazo lo empuja con tamaño de sobra, pero cuesta abajo, sin fondo.
- Una fuerza oculta que se haga fuerte también da de sobra, y también es una cuesta.

**Paso 8. Lo que decide esto.**

- **M56** conserva una SO(8) oculta. Tiene quien empuje. Falta quien frene.
- **M50** no tiene supercompañeras. Tiene quien empuje. Falta quien frene.
- **M64, en su punto guardado, solo conserva nuestras fuerzas.** Nadie empuja: el dilatón queda sin masa. Excluida ahí. He buscado otros puntos de la misma cuerda: sí los hay con una SU(4) oculta entera, nuestras fuerzas intactas y las parejas de más de Q y de u pesadas. A esa SU(4) aún le sobra materia ligera.

**Paso 9. Los campos encendidos también tiran.** Un campo con valor S que quede libre tira de una masa proporcional a S con α = M_P / S. Como S es 8 a 32 veces menor que M_P, tira fuerte. M64 tiene tres de esos tamaños sueltos, y juntos tiran de un protón entre 65 y 93 veces la gravedad. *La condición no es solo para el dilatón: es para todo tamaño libre.*

## 2. Impuesto y deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Giro solo a la derecha, nivel árbol para g y M_s | impuesto | – |
| El valor del Higgs sigue a la escala de la cuerda | **impuesto**; nadie sabe qué lo fija | caso alternativo en la tabla |
| X = 19,5 a 25 (M56), 24 (M64) | tomado de sus informes | – |
| Con 17/3 (M50) el electromagnetismo no cabe | conocido (`core-m50`) | uso 8/3 en la fila «solo conocidas» |
| Dos escalares neutros frente a veinte | deducido, R12201 | *symbolic* |
| α de protón y electrón | deducido | *heuristic*: un lazo, umbrales simples |
| Ti − Pt | deducido con las cargas publicadas | *heuristic*; los autores dan números nucleares aproximados |
| M64 sin fuerza oculta en su punto | deducido del punto guardado | *numerical* |
| Su dilatón queda sin masa | deducido | *argumento físico*: con supersimetría entera los lazos no dan energía |

## 3. El cálculo del tirón

**3.1. Normalización.** L = (M_P²/2) × [R − 2(∂φ)²], g = e^φ, M_s = g M_P/2, masas en unidades de M_P. Potencial: −G m m′ (1 + α α′ e^(−r/λ)) / r, con α = d ln m / d ln g.

**3.2. Desde la amplitud.** El polo sin masa de la cuerda es el producto de un factor izquierdo y otro derecho:

(k·k′ + P·P′) × (k·k′ + carga derecha).

1. Con el giro solo a la derecha no queda ninguna carga derecha. El segundo factor es k·k′ a secas.
2. Sale (k·k′)² más el término de las fuerzas, (k·k′)(P·P′).
3. El gravitón solo pone (k·k′)² − m²m′²/2.
4. La diferencia, + m²m′²/2, no depende de la velocidad. Es un escalar con α α′ = 1.

*Symbolic.* Vale para los estados pesados de la cuerda. En reposo, gravitón y dilatón tiran lo mismo. Es la extensión a masa grande del polo de `build-amp` (R17109), con la carga derecha a cero. No es la amplitud de un electrón: para él uso la derivada de la masa.

**3.3. El protón.** Un lazo:

d ln Λ = 1 + [4πX + Σ Δb × (e − 1)] / 9.

- 9 es el coeficiente del color con tres quarks ligeros.
- Cada partícula con color que pesa entre medias suma su Δb: 2/3 por c, b y t; 4 por gluinos y squarks juntos. e es cuánto cambia *su* masa con g, en la misma cuenta.
- El protón: el 95 % sigue a Λ y cerca del 5 % sigue a la masa de los quarks.

| Caso | α protón | α electrón | Ti − Pt | Fuerza / gravedad | λ máximo (µm) | Masa mínima (meV) |
|---|---:|---:|---:|---:|---:|---:|
| Solo partículas conocidas, X = 49,1 | 66,6 | 2 | 0,191 | 4430 | 9,6 | 20,5 |
| M56, X = 19,5 | 27,1 | 2 | 0,081 | 734 | 11,9 | 16,6 |
| M56, X = 25 | 34,4 | 2 | 0,102 | 1185 | 11,2 | 17,6 |
| M56, X = 19,5, Higgs y compañeras siguen a su SO(8) | 55,0 | 43 | 0,041 | 3020 | 10,0 | 19,7 |
| M64, X = 24 | 33,1 | 2 | 0,098 | 1095 | 11,3 | 17,4 |
| M56, X = 19,5, electrón con tres valores | 27,9 | 5 | 0,074 | 777 | 11,8 | 16,7 |

*Heuristic.* La franja de R12230, 1200 a 7400, es compatible: aquel cálculo no fijaba X y usaba otro reparto para las demás masas. Aquí la intensidad queda atada a X.

**3.4. La diferencia entre materiales.** Cargas de Damour y Donoghue (ecuaciones de Q_m̂, Q_δm, Q_me y Q_e). Ti menos Pt: −2,66 × 10⁻³ en la masa de los quarks, −1,99 × 10⁻³ en la parte eléctrica. La primera va multiplicada por (α de los quarks − α de Λ), que es unas −30 o más; la segunda, por el cambio de la fuerza eléctrica, cerca de 1. Manda la primera.

**Una observación.** Sin masa, la diferencia relativa de caída es casi 2,7 × 10⁻³ sea cual sea X, porque α se cancela arriba y abajo. *No hay elección de X que salve un dilatón sin masa.* Baja solo cuatro veces si los quarks siguen a la misma fuerza oculta.

## 4. Los datos, abiertos por mí

- **MICROSCOPE,** [arXiv:2209.15487](https://arxiv.org/abs/2209.15487), fuente completa: η(Ti, Pt) = (−1,5 ± 2,3 ± 1,5) × 10⁻¹⁵. Uso el centro más dos errores, 7,0 × 10⁻¹⁵.
- **Cassini,** a través de la revisión de Will, [arXiv:1403.7377](https://arxiv.org/abs/1403.7377): γ − 1 = (2,1 ± 2,3) × 10⁻⁵. No he abierto el original de Nature.
- **Balanza de torsión,** [arXiv:2002.11761](https://arxiv.org/abs/2002.11761): a intensidad 1, alcance menor que 38,6 µm. Para intensidades mayores he leído la curva en los vectores de su figura. *Control:* a intensidad 1 recupero 38,6 µm y 5,1 meV.
- **Por debajo de 8 µm** manda [arXiv:1410.7267](https://arxiv.org/abs/1410.7267), que permite intensidades mucho mayores que estas.
- **Relojes,** [arXiv:2010.06620](https://arxiv.org/abs/2010.06620), resumen: α eléctrica cambia menos de 1,0(1,1) × 10⁻¹⁸ al año.

## 5. Quién le da la masa

**5.1. Una regla de una línea** (*symbolic*). Si la energía es suma de dos potencias de g, a·g^p + b·g^q, en cualquier punto de reposo se cumple

  curvatura = − p × q × energía.

Con p y q positivos, un valle tiene energía negativa y un punto de energía positiva es una cima. Es la versión en números del problema de Dine y Seiberg (conocido; no he abierto su artículo).

**5.2. La tabla.** Lo que hace falta: 0,02 eV, o sea 2 × 10⁻¹¹ GeV.

| Quién empuja | Tamaño que daría | ¿Lo sujeta? |
|---|---|---|
| **(a) Un lazo sin supercompañeras.** M50: V = +0,116 M_s⁴ (R11109) | 1,5 × 10¹⁷ GeV: sobran 28 órdenes | **No.** V ∝ g⁴, cuesta abajo hacia fuerzas nulas. Con dos órdenes, la única parada es una cima, porque V > 0 |
| (a) con tres órdenes y energía cero | el mismo | Solo si el segundo vale −2 veces el primero y el tercero +1 vez. Pide un segundo orden unas 1200 veces mayor de lo usual |
| (a) cuerdas con V < 0 a un lazo, como la 610 | parecido | Con dos órdenes puede haber valle, con energía negativa de tamaño un tercio de la del lazo: no es nuestro universo |
| **(b) Fuerza oculta.** M56, su SO(8) | gravitino de 10⁴ a 10¹⁰ GeV (R11985): sobran 15 órdenes o más | **No.** Un solo grupo es otra cuesta (R11982 a R11996) |
| (b) M64, punto guardado | **cero** | No hay fuerza oculta. Excluida ahí |
| (b) M64, puntos nuevos con SU(4) | depende de su materia ligera | Sin decidir; y un solo grupo tampoco frena |

*Masa y freno son dos preguntas.* La primera se contesta sola por exceso; la segunda no la contesta ninguna cuerda guardada.

**5.3. M64 con una fuerza oculta** (*numerical*, un programa). Pido D = 0 para todo el grupo, ningún término de tres campos con dos encendidos, los espejos de Q y de u con masa, el Higgs del top ligero, y que un SU(4) entero quede sin tocar.

| SU(4) que se conserva | ¿Hay punto? | Materia que le queda ligera a primer orden |
|---|---|---|
| el primero | no, en esta forma y con valores al cuadrado entre 0,03 y 1 | – |
| **el segundo** | **sí**, con 17 o 18 campos | índice 9 u 11 de 18; b = 12 − 9 = 3 |
| los dos | no, igual | – |

- Con índice 9 la fuerza crece hacia abajo, pero muy despacio, y con esa materia ligera no se espera que condense. *Heuristic.* Hace falta que términos más largos den masa a más parejas.
- **Ventaja de las dos copias.** Nuestra fuerza es la suma de dos, así que cada grupo oculto suelto es el doble de intenso: 1/α = 12, no 24. Si toda su materia pesara, el exponente sería 2π × 12/4 = 18,8. En M56 es 2π × 19,5/6 = 20,4. Daría un gravitino parecido. *Heuristic.*
- No he comprobado en estos puntos cuántos d, dobletes y e quedan ligeros, ni F más allá de tres campos.

**5.4. Los tamaños sueltos de M64.** 21 campos encendidos y 18 condiciones de carga dejan 21 − 18 = 3 tamaños libres con F = 0 a tres campos. La anomalía fija la escala: S / M_P va de 0,032 a 0,130. Mueven las masas de los pares pesados con color, y con ellas el protón: 65 a 93 veces la gravedad en diez sorteos de los coeficientes. *Numerical, condicional.* En total quedan al menos 53 campos neutros ligeros a primer orden; de los otros 50 no digo que tiren.

**M56.** En su punto de 28 valores quedan 13 direcciones libres (R12640), con el mismo problema. Los valores van de 0,014 a 0,16 M_P, luego M_P / S va de 6 a 70. No he calculado su tirón conjunto.

**5.5. Un Higgs afinado empeora las cosas** (*idea a mano, sin comprobar*). He supuesto que el valor del Higgs sigue a la escala de la cuerda. Si en cambio su masa es la resta de dos términos grandes, de tamaño M, que dependen de g de forma distinta, el α del electrón sube como (M / masa del Higgs)². Con M = 10⁷ GeV serían unas 10¹⁰ veces, y la masa mínima subiría a varios eV. En estas cuerdas g es el único mando neutro; por eso el afinado y el dilatón no se pueden separar.

## 6. Qué es predicción

**Si el dilatón pesa mucho, no queda huella.** Ni fuerza a corta distancia ni cambio de las constantes. Con los mecanismos de la tabla (10⁴ GeV o más) su alcance es de unos 2 × 10⁻²⁰ m o menos. *Lo digo como es: aquí no hay señal nueva que buscar.*

**Si resultara ligero, su huella es rígida,** porque hay un solo compañero:

1. *Fuerza corta:* intensidad entre 700 y 4400, atada a X. Medirla sería medir la fuerza del color en la escala de la cuerda: X ≈ 9 × (α − 1) / 4π.
2. *Constantes que cambian:* por cada 1 % que cambie la fuerza eléctrica, el cociente protón/electrón cambia un 26 a 30 %. Es el conocido factor de unas 38 de Calmet y Fritzsch para la escala del color ([hep-ph/0112110](https://arxiv.org/abs/hep-ph/0112110)), aquí con las partículas de estas cuerdas. Con el Higgs siguiendo a la fuerza oculta, un 9 %.

**Rodando hoy está excluido.** Con V ∝ g⁴ el dilatón movería la fuerza eléctrica unas 10⁻¹¹ a 10⁻¹⁰ al año; los relojes dejan 10⁻¹⁸. *Heuristic.*

**Qué pondría la clase en apuros.**

- Una fuerza nueva entre masas, de alcance micrométrico, con intensidad entre 0 y unas 500: no sería este dilatón. Tendría que ser un campo encendido suelto.
- Un cambio de las constantes con otra proporción.
- Dos fuerzas escalares distintas del tamaño de la gravedad en una cuerda sin tamaños sueltos.

Son condiciones sobre la clase *con el dilatón ligero*. Con él pesado, estas pruebas no la tocan.

## 7. Nuevo y conocido

| Línea | Origen |
|---|---|
| El dilatón tira de la materia y el color manda | conocido. Leído en [Damour y Polyakov](https://arxiv.org/abs/hep-th/9401069), factor cerca de 40; Taylor y Veneziano, no abierto |
| Cargas de cada átomo | conocido, [Damour y Donoghue](https://arxiv.org/abs/1007.2792) |
| Un dilatón sin masa está excluido | conocido; R12230 lo tenía sin números de caída |
| Dos escalares neutros frente a veinte | R12201 |
| Curvatura = −p q × energía | elemental; el problema es conocido |
| 17 a 21 meV, leídos a la intensidad de cada cuerda | nuevo aquí; corrige al alza los 5,1 meV de R12230 |
| Aplicación a M50: su lazo positivo no se frena con dos órdenes | nuevo aquí |
| M64 excluida en su punto guardado, y puntos con SU(4) | nuevo aquí |
| Los tamaños sueltos de M64 tiran 65 a 93 veces la gravedad | nuevo aquí |

*Nuevo* quiere decir en este repositorio. No he hecho una búsqueda completa.

## 8. Límites

- Un lazo y α₃ = 0,118. Los umbrales de la cuerda no están.
- El α del electrón depende de qué fija el Higgs. Es la parte más débil. El del protón casi no depende.
- La curva experimental supone una intensidad igual para todos los materiales; la diferencia, menor del 1 %, no importa.
- M50 gira en los dos lados y tiene 18 tamaños neutros. A ella la frase «un solo compañero» no se le aplica; su lazo sujeta esos tamaños en el toro, no el dilatón.
- Para la exclusión de M64 supongo la supersimetría entera, que es lo que tiene ese punto. Si algo de fuera la rompe, hay que nombrarlo.
- No miro cosmología: allí pide mucho más, unos 70 TeV (R12231).
- De las 32 frases de la ley no rompo ninguna a sabiendas; no lo he repasado una por una.

**Ejecutado:** `couple`, `data`, `hold`, `m64`, `hidden` y `ruff`. Ni pytest ni Lean. `m64` y `hidden` usan `build_onetop.py` y su punto, que están en la rama `build-planefam` y no integrados.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17327 | With a right-only turn the massless pole between heavy string states is (k.k')(k.k' + P.P'): graviton plus one scalar with alpha alpha' = 1, equal pull at rest | symbolic; known kind of result |
| R17328 | The dilaton coupling of the proton is 1 + 4 pi X/9 up to thresholds, X = 1/alpha_3 at the string scale: 27 to 34 for M56, 33 for M64, 67 with only the known particles; the electron has 2 plus one per field value if the Higgs value follows the string scale | heuristic, one loop |
| R17329 | Titanium minus platinum: 0.04 to 0.19; a massless dilaton would give a differential fall near 3e-3 (8e-4 if the quark masses follow the hidden force), 1e11 to 4e11 times the MICROSCOPE limit, and gamma - 1 = -2.00, 3e4 times the Cassini limit | heuristic + literature |
| R17330 | Read at its own strength (700 to 4400 times gravity) the 2020 torsion balance asks for a range below 9.6 to 11.9 micrometres, a dilaton above 17 to 21 meV; sharpens the 5.1 meV of R12230 | heuristic + literature |
| R17331 | For an energy a g^p + b g^q every resting point has second derivative -p q V: with p, q > 0 a minimum has V < 0; the one-loop V > 0 of M50 can only be stopped at a maximum by a second power | symbolic; known problem |
| R17332 | Three consecutive loop orders at V = 0 need the ratios 1 : -2 : 1; in M50 that asks a second order about 1200 times its usual size | symbolic + heuristic |
| R17333 | At its stored point string M64 keeps no hidden force and unbroken supersymmetry, so nothing found gives its dilaton a mass: excluded there by free fall | numerical content + physical argument |
| R17334 | M64 has points with D = 0, no three-field term with two values, heavy mirrors of Q and u, our forces and one whole hidden SU(4); the light matter of that SU(4) has index 9 or 11 of 18 at first order; none of this form keeps the other SU(4) or both | numerical, one program |
| R17335 | The stored point of M64 has three free sizes up to three-field F; through the coloured thresholds they pull two protons 65 to 93 times harder than gravity | numerical with ten draws, conditional |
| R17336 | A free field value S pulls a mass proportional to S with alpha = M_P/S, 8 to 32 in M64: every free size, not only the dilaton, needs a mass | symbolic + numerical sizes |
| R17337 | If the constants moved through the dilaton, the proton to electron ratio would move 26 to 30 times more than the electric strength (9 if the Higgs value follows the hidden force) | heuristic; known kind of relation |
| R17338 | If the Higgs mass is a difference of terms of size M with different powers of g, the dilaton coupling of light masses grows as (M/m_H)^2 | conjecture, by hand |

R17339 a R17346 quedan libres.

**Mapa.** M64: *abierta*; su punto guardado, *descartado* (dilatón sin masa); los puntos con SU(4), *abiertos*. M56: *candidata*, sin cambio; necesita freno para el dilatón y masa para 13 direcciones. M50: *laboratorio*, sin cambio.

## 10. Siguiente paso exacto

Uno: **en los dos puntos de M64 con SU(4) e índice 9, buscar términos de cuatro a seis campos que den masa a su materia oculta, con la regla de los ceros de `build-tower`.** Si el índice ligero baja a cero, M64 tiene una fuerza oculta que condensa con 1/α = 12 y da una escala de supersimetría calculable. Si no baja de 4, esa SU(4) no empuja y M64 queda con el dilatón sin masa.
