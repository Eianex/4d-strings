> **Nota del 1 de enero de 2027, de build-own.** El freno de los seis campos (R18398, R18399) vale solo con los dobletes de la división congelados. Con ellos sueltos, la energía de 9:0 cae ya a nivel clásico y el freno no la para, porque dos de los seis se apagan. Ver [build-own](build-own.md).

**Qué se construye:** la energía de la cuerda 9:0 en función de la intensidad de las fuerzas, g, y del tamaño de los campos encendidos, x, con la fuerza oculta SU(8) incluida.
**Qué cambia:** *una parte de x sale de la cuerda.* En N30 hay seis campos que un lazo enciende y un producto de seis campos frena, cerca de 0,55 veces la masa de la cuerda. Detrás se encienden otros cuatro. Los otros 20 no: N30 entero no es un punto de reposo, y su x sigue elegido. S y g también: a la fuerza oculta le faltan nueve órdenes de magnitud o más para fijarlos.
**Nuevo y comprobación, elegido:** nuevo, los seis campos con su freno, el no-go en g, y que el empuje de la fuerza anómala lo dan las cargas de los *escalares* y no las de los fermiones. Comprobación: rango 22, b de SU(8), anomalía universal. Elegido: la cuerda, qué campos forman N30, g² = 0,37 y el tamaño de orden uno de un producto de seis campos.

# build-hold: qué puede sujetar los campos y la fuerza en 9:0

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18390 a R18409, solo propuestas. Un autor, sin lector. *La sección A se escribió y se subió antes de calcular (f37f9777) y no se ha tocado; sus correcciones están en el apartado 1.*

## Para el propietario

**Paso 1. La pregunta.** En 9:0 ponemos tres números a mano: la intensidad de las fuerzas (g), el tamaño de los campos encendidos (x) y el del campo S. ¿Los puede fijar la propia cuerda? Algo se queda quieto cuando un empujón hacia fuera y otro hacia dentro se compensan. Hay que buscar los dos empujones.

**Paso 2. Quién empuja g.** Cada pieza de la energía lleva su potencia de g²:

    nivel árbol:   g²
    un lazo:       g⁴      ← medido, negativo
    dos lazos:     g⁶      ← nadie lo ha calculado
    fuerza oculta: g⁴ × un número pequeñísimo

*Un lazo solo empuja siempre hacia el mismo lado: fuerzas más intensas.* Para frenar hace falta otra pieza del tamaño del lazo.

**Paso 3. La fuerza oculta no llega.** Una fuerza como SU(8) se hace fuerte a una energía Λ, y su energía de vacío va como Λ⁴. Con nuestras fuerzas, Λ es 0,0007 veces la masa de la cuerda como mucho. Elevado a la cuarta son 10⁻¹³, y el lazo es 10⁻². *Además el signo más probable es el malo.* En una fuerza que confina, como el color, la energía baja, no sube.

**Paso 4. x sí tiene sus dos empujones.** Entre los 30 campos de N30 hay seis especiales:

1. Encenderlos juntos e iguales no cuesta nada a nivel árbol.
2. La media de sus seis masas al cuadrado es negativa. *El lazo los enciende.*
3. Su primer freno es un producto de los seis a la vez. No hay ninguno de tres, cuatro ni cinco.

Un freno de seis campos crece muy deprisa: no se nota con valores pequeños y frena en seco cerca de la masa de la cuerda. Igualando empujón y freno:

    φ = 0,55 · M_s, con g · φ = 0,33

El número que no sé es el tamaño exacto del producto, pero casi no importa: *si fuera diez veces mayor, φ bajaría solo 1,8 veces.* Nosotros poníamos x entre 0,6 y 0,8. Sale del mismo orden sin elegirlo.

**Paso 5. Lo que falla.** He dejado libres los 30 campos, con un tope a ese tamaño. Se encienden 10 y 20 se quedan apagados. Sobran todavía fuerzas que no vemos, y *hay campos con color de masa al cuadrado negativa*. Así que la cuerda elige el tamaño de algunos campos, pero no elige N30, y el color sigue sin estar a salvo.

**Paso 6. Una regla nueva.** En 9:0 hay una fuerza U(1) «anómala»: sus cargas no suman cero, y eso crea un empujón sobre los campos con carga. Con supercompañeras se calcula sumando las cargas de los fermiones. *Sin supercompañeras, los fermiones y los escalares ya no van juntos, y las dos sumas tienen signos contrarios.* He mirado las masas ya calculadas: siguen a la suma de los **escalares**, en dirección y en tamaño, sin ajustar nada. Hay artículos que usan la de los fermiones en cuerdas sin supercompañeras; en las nuestras esa cuenta daría el empujón al revés.

**Paso 7. Qué pieza falta.** Para quedarse quieta con energía cero, la cuerda necesita una energía **positiva de nivel árbol** y un segundo lazo positivo. Flujos y devanados no sirven aquí: 9:0 no tiene ningún radio libre donde ponerlos. *La pieza que sí existe y nadie ha calculado es el segundo lazo.* Ahí está el siguiente número que decide.

**Qué decisión permite tomar.** Dejar de buscar en la fuerza oculta. Buscar el punto bueno entre los que contienen esos diez campos, que son los que la cuerda enciende, y tratar g como número elegido mientras no haya segundo lazo.

## 1. Correcciones a la sección A

- **A2, signo de la energía.** Escribí «negativa» con demasiada seguridad. En SU(3) sin quarks el condensado de gluones sale positivo, 0,077 GeV⁴, pero con una ambigüedad de definición de 0,087 GeV⁴ (Bali, Bauer y Pineda, arXiv 1403.6477, leído). T. Lee (arXiv 1810.08910, leído) sostiene que no se puede separar del vacío perturbativo; da la misma fórmula, energía = ⟨β G² ÷ 8g⟩ + parte perturbativa. *El signo negativo es el valor central, no un hecho.* `literature` El no-go por tamaño del apartado 3 no depende del signo.
- **A2, tamaño de ε.** Con ese número, |ε| es cerca de 8 para SU(3) y 57 para SU(8) si crece como N² (`heuristic`; uso Λ = 0,24 GeV de memoria). Con |ε| = 57, SO(44) sí tendría tamaño suficiente: lo que dije de ese grupo solo vale con ε = 1. Para SU(8) no cambia nada.
- **A5** usaba Λ = 10⁻⁵ M_s. Sin materia es 7 · 10⁻⁴, y S sale 4 · 10⁻⁹ a 10⁻⁸. Sigue faltando un factor de un millón.
- **A5 y A7 daban por hecho que x solo podía venir de la fuerza oculta.** Falso: viene del lazo (apartado 4).

## 2. Lo que hay en 9:0 (`numerical`, `build_hold.py content 9`)

| | 9:0 | 10:0 |
|---|---:|---:|
| b de SU(8) con toda su materia | 17,0 | 17,0 |
| b sin materia; de Sp(8) sin materia | 29,3; 18,3 | igual |
| rango de la izquierda | 22 de 22 | 22 de 22 |
| escalares sin ninguna carga | **0 de 764** | 0 de 764 |
| suma de Q en la dirección anómala, fermiones | 36,7 | 48,0 |
| la misma, escalares de la mano buena | **−29,7** | **−32,0** |

- Materia de SU(8): fermiones 28 + 4 antiochos + 70; escalares, un 28 y ocho ochos complejos.
- **Radios: ninguno libre, en las dos.** El giro está solo en la derecha y los 22 números de la izquierda son cargas que se conservan, así que ningún radio es neutro. Los únicos tamaños libres son el dilatón y los campos con carga. `symbolic` el argumento, `numerical` la cuenta
- **Hay un U(1) anómalo**, y es universal: suma de Q · T(SU(8)) = suma de Q ÷ 24, y 4 · suma de Q³ = suma de Q, exactos. Por eso el axión que acompaña al dilatón no queda libre: se mezcla con ese U(1). `symbolic` a partir de las sumas
- Q tiene nivel uno: Q = q ÷ √2, con q de longitud uno en la red.

## 3. El acoplamiento

**No-go** (`symbolic`, sección A3). V = u² (−c₀ + c₁ u + ε E), con u = g². Con ε negativo y u < A ÷ 2, todo mínimo tiene V < 0. *Fuera queda* un tercer lazo grande y positivo.

**Tamaño** (`numerical`, `build_hold.py numbers`; u = 0,37; hace falta 0,0247):

| Fuerza oculta | b | Λ ÷ M_s | E (1 + A ÷ 2u) | ε que haría falta |
|---|---:|---:|---:|---:|
| Sp(8) sola | 18,3 | 9 · 10⁻⁶ | 10⁻¹⁹ | 2 · 10¹⁷ |
| SU(8) con su materia | 17,0 | 4 · 10⁻⁶ | 4 · 10⁻²¹ | 6 · 10¹⁸ |
| **SU(8) sola, la cota** | 29,3 | 7 · 10⁻⁴ | 4 · 10⁻¹² | **7 · 10⁹** |
| E8 sola, otra cuerda | 110 | 0,14 | 0,002 | 12 |

Con u = 0,48 harían falta aún 10⁷. **SU(8) no fija g, con ningún signo.**

**Las piezas de g⁶ que sí conozco:**

- El empujón anómalo al cuadrado, + ξ² ÷ 2 = **+0,003**. Signo bueno, 14 veces pequeño para el mínimo.
- Los campos de build-pot20 que bajan hasta su fondo: −0,036. *Signo malo, y mayor.*
- El resto del segundo lazo: no calculado.

**Dos finales posibles con u = 0,37:**

1. *Un lazo más dos lazos.* Hace falta c₁ = +0,0445. Sale V = −7 · 10⁻⁵ M_P⁴: un espacio anti-de Sitter de radio 200 longitudes de Planck. *No es nuestro mundo, que mide 10⁶⁰.* No mata la cuerda: dice que falta una pieza.
2. *Nivel árbol + un lazo + dos lazos, con V = 0.* Hace falta c₁ = +0,033 y t = +0,0046. Esa t equivale a una carga central de 0,0034 de más en la hoja de la cuerda (`heuristic`, con la fórmula corriente del dilatón fuera de dimensión crítica, escrita de memoria). *Los pasos que conozco son mucho mayores. No tengo candidato.*

## 4. x: los seis campos de N30

Campos 46, 52, 595, 610, 673 y 679. Todos neutros para nuestras fuerzas y para SU(8). `build_hold.py slope` y `lift`.

- **D = F = 0 exacto** con los seis iguales: 3 · 10⁻³⁰. 50 de 50 búsquedas, con todos los signos, acaban en la misma pendiente. `numerical`
- **Pendiente: −0,0023 ± 0,0006** (−0,0035 con la tabla de build-loop20) por unidad de suma de φ² (en g² M_s²). Las seis masas: +0,059, +0,010, −0,015, +0,042, −0,024 y −0,093. *Ninguna otra combinación de N30 con D = F = 0 baja más.* `numerical`; la corrección y el error, `heuristic`: malla de z más fina, −0,0030; cola más alta, −0,0031; extrapoladas las dos como en build-loop20.
- El empujón anómalo se cancela aquí, porque las seis cargas suman cero. Lo que queda es la parte propia de cada campo.
- Si 46 se mezcla con 20 y 595 con 582, que tienen las mismas cargas, la pendiente solo puede bajar más: una mezcla siempre baja la menor.
- **El freno.** Productos permitidos por cargas y por las reglas de la derecha, con todos los campos o todos menos uno dentro de los seis: ninguno con 3, 4 o 5 campos; **ocho con 6** (el de los seis, y los cambiados por 20 o 582). `numerical`

*La cuenta* (`heuristic`): con a = g φ y W = λ a⁶,

    V = −6 · 0,0023 · a² + 6 · λ² a¹⁰ ÷ g²   →   a⁸ = 0,0023 · g² ÷ (5 λ²)

| λ | a = g φ | φ ÷ M_s |
|---:|---:|---:|
| 10 | 0,19 | 0,31 |
| **1** | **0,34** | **0,56** |
| 0,1 | 0,60 | 0,99 |

*a ∝ λ^(−1/4) y a ∝ g^(1/4): casi no depende de g.* Los dos productos de más, con 20 y 582, bajan a un 4 %. Con la relación de build-pot20 entre φ y nuestra x (0,2 ↔ 0,15), sale x entre 0,4 y 0,55. Habíamos puesto 0,6 a 0,8.

**¿Qué se enciende detrás?** (`numerical`, `chain`; los 30 campos libres, seis de seis búsquedas iguales; el tope sustituye a los frenos)

| Tope de φ² | Se encienden | Cargas rotas, de 10 | (4,2,1) menor | (6,1,1) menor | S |
|---:|---:|---:|---:|---:|---:|
| 0,1 | 7 | 7 | −0,017 | −0,010 | +0,016 |
| 0,3 | **10**: los seis, 568 y 656, y 47 y 608 con poco | 8 | −0,012 | −0,026 | +0,017 |

*Las masas son en g² M_s². Los Higgs (1,2,2) siguen todos negativos.* Quedan 3 fuerzas de más sobre las nuestras y SU(8), contando los que rompen como apagados. **El color no está a salvo**: a este orden, N30 no se sostiene por un lazo. No incluye las masas que dan productos de cuatro o más campos, que a este tamaño cuentan.

**Qué corrige.** build-nine y build-pot20 dicen que el lazo apaga los campos de 9:0. Es cierto para la media de los 30 (+0,015 a +0,025) y para el punto de 35 campos (+0,0012). *En N30 hay una dirección que se enciende.* La media de un conjunto no basta: hay que mirar la peor dirección.


## 5. La fuerza oculta sobre S y x

- S se enciende seguro, pero con 4 · 10⁻⁹ a 10⁻⁸ M_s (Λ de SU(8) sola, y de 0,3 a 1). Hacen falta 0,03 a 0,3. Al revés: S = 0,03 pide Λ = 0,09 M_s, es decir b = 89. *SU(8) no puede.* `heuristic`
- x: φ cerca de 6 · 10⁻⁵ M_s. Contra +0,008 g² no cuenta. `heuristic`
- **Lo que sujeta S apagado es el empujón anómalo.** Su masa al cuadrado es +0,0335, y el empujón solo ya da +0,039. Si otros campos lo cancelaran del todo, quedaría −0,006 y S se encendería. Con los diez campos encendidos baja a la mitad, +0,017: *va en esa dirección y no llega.* `numerical` las masas, `conjecture` que S llegue a encenderse.

## 6. La regla del empujón sin supercompañeras

Regla: masa al cuadrado = ξ · Q + resto, con **ξ = (suma de Q de los escalares) ÷ 48π²**, en M_s² y por g². *De dónde sale:* la energía D solo la notan los escalares, y cada uno fluctúa 1 ÷ 48π² en un lazo. Con supercompañeras es la fórmula conocida.

Ajusto las 318 masas de build-loop20 con una constante y un vector ξ en las U(1) libres, y lo comparo con las dos sumas (`numerical`, `build_hold.py push`):

| | 9:0, 8 U(1) | 10:0, 7 U(1) |
|---|---:|---:|
| tamaño ajustado de ξ | 0,078 | 0,061 |
| suma de los escalares: tamaño; coseno | **0,080; +0,95** | **0,068; +0,93** |
| suma de los fermiones: tamaño; coseno | 0,077; −0,65 | 0,101; −0,93 |
| coseno con las masas repartidas al azar, 2000 veces: dispersión; mayor | 0,33; 0,86 | 0,33; 0,92 |

- *Sin ajustar nada*, restar la regla baja la dispersión de las masas de 0,034 a 0,027 y su media de 0,016 a 0,007 en 9:0.
- No es exacta: los estados pesados añaden un 10 a 20 %. Por eso es `numerical` en dos cuerdas y no un teorema. El reparto al azar trata como independientes campos que van en familias; su significado es aproximado.
- **Literatura.** El término existe en cuerdas sin supercompañeras: Avalos, Faraggi, Matyas y Percival, arXiv 2302.10075 y 2306.16878 (leídos en parte). Calculan la subida de energía con la suma de Q de la cuerda con supercompañeras y dicen que los dos lazos están «adoptados» de ese caso. *En 9:0 y 10:0 hay que usar los escalares.* Con eso la subida es 0,003 · g², frente a 0,0247: no llega.

## 7. La tabla

| Pieza | Potencia de g² | Signo | Tamaño (M_P⁴ ÷ 16) | ¿La tiene 9:0? |
|---|---:|---|---:|---|
| D y F | 1 | ≥ 0 | 0 en los seis campos | sí |
| un lazo | 2 | − | 0,0247 | sí, `numerical` |
| seis campos encendidos | cerca de 2 | − | 0,002 | sí, `heuristic` |
| empujón anómalo | 3 | + | 0,003 | sí, `numerical` |
| resto de dos lazos | 3 | ? | hace falta +0,033 a +0,045 | sí, **sin calcular** |
| SU(8) | 2, con exponencial | − probable | menor que 10⁻¹¹ | sí |
| otra fuerza oculta | igual | − probable | SU(8) ya es el mayor grupo oculto que tiene | no |
| flujos, devanados | 1 | + | | no: no hay radios |
| giro de la derecha | | | | ya usado: es el que quita los radios |
| energía positiva de árbol | 1 | + | hace falta 0,0046 | **no: es la que falta** |

**Sale:** el tamaño de los seis campos, salvo un número de orden uno. **No sale:** S, g, ni x de los 20 que quedan apagados.

## 8. Límites

- Las masas vienen de build-loop20, solo la parte diagonal. Ese cálculo no está contrastado por otro autor.
- El tamaño λ del producto de seis campos no está calculado. Solo sé que está permitido.
- El potencial de los seis campos mezcla un lazo de orden cuadrado con árbol de orden diez, y se salta el orden cuarto de un lazo (build-phi4, sin terminar), que a este tamaño puede ser comparable.
- g² = 0,37 está tomado de D20, no de N30. Con 0,48 las conclusiones son las mismas.
- V negativa: nada de esto da un universo casi plano. Ese problema sigue entero.
- *Incidencia de máquina:* una búsqueda de mínimos con N30 dio una energía que baja sin fin; era el primer aviso de la dirección de los seis campos, porque esa cuenta no llevaba el freno. Un cálculo de precisión lo paré yo mismo por su PID para rehacerlo solo con las dos mallas que importan.

## 9. Títulos propuestos

- **R18390** (`symbolic`): Coupling dependence of a heterotic string without superpartners at fixed a = g phi: tree u, one loop u^2, two loops u^3, hidden force u^2 exp(-32 pi^2 / b u), in units M_P^4/16.
- **R18391** (`symbolic`): With one loop, two loops and any number of confining forces of negative energy, every minimum in the coupling below A/2 has negative vacuum energy.
- **R18392** (`numerical`): b of the hidden SU(8) in 9:0 and 10:0 is 17 with its matter, 88/3 without.
- **R18393** (`numerical`): The energy of the hidden SU(8) is at least nine orders of magnitude (at order-one coefficient) below the one-loop energy at g^2 = 0.37; it fixes neither g nor S nor x.
- **R18394** (`numerical`): 9:0 and 10:0 have no neutral scalar: no free radius; the left rank is 22.
- **R18395** (`numerical`): 9:0 and 10:0 have one anomalous U(1) with universal ratios 1/24 and 1/4.
- **R18396** (`numerical`): In both strings the charge-linear part of the one-loop scalar masses follows the sum of the charges of the scalars over 48 pi^2 (cosine 0.95 and 0.93, size within 2 % and 10 %), opposite to the sum over the fermions.
- **R18397** (`numerical`): N30 contains six fields with D = F = 0 exactly whose mean one-loop mass squared is negative.
- **R18398** (`numerical`): The first superpotential product that lifts that direction has six fields.
- **R18399** (`heuristic`): One loop against the six-field product gives phi = 0.55 M_s, as coefficient^(-1/4) and g^(-3/4); order-one coefficient not computed.
- **R18400** (`heuristic`): A flat vacuum at g^2 = 0.37 asks for a tree energy +0.0046 and a second loop +0.033 in units M_P^4/16.
- **R18401** (`conjecture`): With the anomalous push cancelled, S has mass squared -0.006 and turns on.
- **R18402** (`numerical`): On the 30 fields of N30, one loop with D and F turns on ten and leaves twenty off; coloured scalars stay negative, so N30 is not a rest point at this order.

R18403 a R18409 quedan libres.

## 10. Siguiente paso exacto

1. Entre los conjuntos de 9:0 ya guardados con nueve masas, **quedarse con los que contienen 52, 568, 595, 656, 673 y 679**, y mirar si alguno deja positivo el color con estos tamaños. Basta una lista y `chain`. Es lo primero.
2. El número λ del producto 46 · 52 · 595 · 610 · 673 · 679: una amplitud de seis campos a nivel árbol.
3. El segundo lazo, c₁: solo su signo ya decide si g puede pararse.

## 11. Líneas para el mapa

- 9:0 no tiene radios libres; lo único libre es el dilatón y los campos con carga.
- La fuerza oculta no fija g, S ni x: faltan nueve órdenes o más.
- Seis campos de N30 se encienden solos y se frenan cerca de 0,55 M_s; otros cuatro detrás, 20 no, y el color no queda a salvo.
- Sin supercompañeras, el empujón anómalo lo dan los escalares.

## A. A mano, antes del cálculo

### A1. Las potencias de g

Llamo u = g². En la cuerda heterótica la masa de la cuerda no es fija si se mide en unidades de Planck: M_s = g M_P ÷ 2 (es la relación que ya usa build-loop20). Por eso M_s⁴ = u² M_P⁴ ÷ 16. Todo se mide en M_P⁴ ÷ 16.

Un campo encendido se puede medir de dos maneras: φ, en unidades de M_s, o **a = g φ**, que es el número que ve la cuerda. Las masas que da son a · M_s. *Con a fijo, cada lazo añade un factor u, y nada más.*

| Pieza | Con M_s = 1 | En M_P⁴ ÷ 16 | Signo |
|---|---|---|---|
| D y F, nivel árbol | λ a⁴ ÷ u | λ a⁴ · u | positivo o cero; cero en N30 |
| un lazo, punto vacío | −c₀ | −c₀ · u² | c₀ = 0,0247 |
| un lazo, campos encendidos | μ a² | μ a² · u² | μ = +0,008 de media |
| dos lazos | c₁ u | c₁ · u³ | **nadie lo ha calculado** |
| fuerza oculta | ε Λ⁴ | ε · u² · exp(−A ÷ u) | ver A2 |

*Corrección al encargo.* La escala de confinamiento es Λ = M_s exp(−8π² ÷ (b u)), con nivel k = 1. La **energía** va como Λ⁴, así que su exponente es cuatro veces mayor: A = 32π² ÷ b = 316 ÷ b. Y no hay factor extra de 1 ÷ M_P², que es lo que aparece con supercompañeras. `symbolic`

### A2. b, y el signo de la energía de confinamiento

Sin supercompañeras (T = 1/2 para un ocho):

    b = (11/3) · 8 − (2/3) · Σ T(fermiones de una mano) − (1/3) · Σ T(escalares complejos)

- SU(8) sola: 29,3, luego A = 10,8. Sp(8) sola: 18,3, luego A = 17,2.
- **La materia solo puede bajar la energía en valor absoluto.** Si una partícula pesa m y se retira, Λ es la de la fuerza sola multiplicada por una potencia positiva de m ÷ M_s, que es menor que 1. *SU(8) sin materia es la cota superior. No hace falta fiarse de ninguna masa.*

**Signo.** En una fuerza sin supercompañeras, la regla de la traza dice: energía = −(b ÷ 32) · ⟨α G² ÷ π⟩. El condensado de gluones del color es positivo en los ajustes y en la red, así que la energía es **negativa**, ε < 0. En el color, unos −0,003 a −0,004 GeV⁴, del tamaño de Λ⁴. *Lo que no se sabe:* el número exacto para SU(8), y el signo si queda materia de una sola mano sin masa. Referencias, al abrirlas.

### A3. El no-go

Sea V = u² F(u), con F = −c₀ + c₁ u + ε E y E = exp(−A ÷ u).

Punto parado: 2F + u F' = 0, luego **V = −u³ F' ÷ 2**. Mínimo: 3 F' + u F'' > 0.

**Un lazo más la fuerza oculta (c₁ = 0).** La condición es

    ε E · (1 + A ÷ 2u) = c₀

| c₀ | ε | Qué hay |
|---|---|---|
| positivo (9:0: V negativa) | negativo (confinamiento corriente) | nada: todo empuja a acoplamiento fuerte |
| positivo | positivo | un mínimo, con V negativa |
| negativo (V positiva, como 10:19) | negativo | un máximo |
| negativo | positivo | nada: todo empuja a acoplamiento débil |

**Con los tres términos.** Para que un mínimo tenga V ≥ 0 hace falta F' ≤ 0, y entonces F'' > 0. Pero

    F'' = ε E · A (A − 2u) ÷ u⁴

Si u < A ÷ 2, que es siempre nuestro caso, eso pide ε > 0. **Con ε negativo, ningún mínimo de un lazo, dos lazos y cualquier número de fuerzas que confinan tiene V ≥ 0.** Todo mínimo es anti-de Sitter: un espacio con energía negativa. Vale también para dos fuerzas ocultas a la vez, porque F'' es una suma de términos del mismo signo. `symbolic`

**El único mínimo posible** es entonces de lazos: c₀ > 0 y c₁ > 0, en u = 2c₀ ÷ 3c₁, con V = −c₀ u² ÷ 3. Para que caiga en u = 0,37 hace falta

    c₁ = 2 · 0,0247 ÷ (3 · 0,37) = +0,0445

### A4. Primera cuenta: ¿llega el tamaño?

Con u = 0,37, SU(8) sola y ε = 1: E = exp(−29,1) = 2 · 10⁻¹³, y el lado izquierdo de la condición es 3 · 10⁻¹². Hace falta 0,0247. **Faltan diez órdenes de magnitud**, aunque el signo fuera el bueno.

*¿Y otra fuerza oculta mayor?* El grupo más grande que cabe en la parte izquierda de una cuerda de 4D es SO(44), con b = 154: el lado izquierdo da 0,015. **Ni ese basta con ε = 1.** El número de ε puede ser mayor que 1, así que esto es una indicación de tamaño y no una prueba.

### A5. La ecuación en x

- La fuerza oculta **enciende** campos. Si un campo da masa a los ochos, Λ sube con esa masa, y con ε < 0 la energía baja. *El signo es el que queríamos.*
- Con ochos ligeros la energía es lineal: −y S Λ³. Contra + μ g² S² da S = y Λ³ ÷ (2 μ g²), con M_s = 1. Un término lineal siempre gana a uno cuadrado cerca de cero: **S se enciende seguro.**
- Pero su tamaño es Λ³. Con Λ del orden de 10⁻⁵ M_s sale S cerca de 10⁻¹⁴. Hacen falta 0,03 a 0,3.
- Al revés: para tener S = 0,03 hace falta Λ cerca de 0,1 M_s, y no 10⁻⁵.

### A6. Los radios

Un radio libre es un escalar sin masa y sin carga, hecho de una vibración de la izquierda y otra de la derecha. La derecha de 9:0 gira con (1, 1, 2) ÷ 6. Si la izquierda solo se desplaza y no gira, ninguna vibración de la izquierda compensa el giro. **Predicción: cero radios libres de los 6 × 22 = 132.** Señal para comprobarlo: el rango izquierdo tiene que ser 22 completo (5 + 7 + 10 = 22) y ningún escalar debe tener todas las cargas nulas.

### A7. Qué decide el resultado

- *Sale x, S o g* si alguna pieza con el signo de arriba alcanza el tamaño de un lazo.
- *No sale ninguno* si se confirma A4. Entonces la pieza que falta se nombra por su potencia de g y su signo, no por su nombre de moda.
- Una pieza de nivel árbol positiva, + t · u, cambia el cuadro: V = u (t − c₀ u + c₁ u²) puede tener un mínimo con V = 0 si c₀² = 4 t c₁. *Es la primera candidata.*
