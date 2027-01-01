# build-lifetime: ¿importa la caída, o el vacío dura bastante?

1. **Qué se ha construido.** La vida del vacío de la cuerda 73 frente a su caída, y una prueba de la caída con todos los frenos de cuarto orden.
2. **Qué cambia.** *«Cae» no basta para descartar una cuerda.* La vida de 73 queda sin decidir. Y cinco cuerdas apartadas por «parejas que caen» no caen a cuarto orden. Dos pasan a la mesa: **13:3** y **4:1**.
3. **Nuevo:** el umbral, la acción de 73 con tope de campo, la corrección de la prueba de parejas y el estado que causa el choque fuerte. **Comprobación:** la acción sin masas, 8π²/3λ, y el K de build-onetest.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18526 a R18529 y R18620 a R18629, solo propuestas. Un autor, sin lector. Datos: `data/build_lifetime.txt`. Código: `scripts/build_lifetime.py`. *La parte A se escribió y subió antes de los números (fe8bc5f7); después solo corregí la última columna de la tabla de A7, mal redondeada.*

## Para el propietario, por pasos

**Paso 1. La duda.** Una bola en un hueco no está en el sitio más bajo si hay un valle más hondo al otro lado del monte. En física cuántica puede atravesar el monte. Pero si tarda más que la edad del universo, no pasa nada. ¿Es ese el caso de 73?

**Paso 2. La cuenta.** La probabilidad de atravesar es e^(−S). S se llama acción: crece con el monte. El universo observado es tan grande y tan viejo, en unidades de la cuerda, que hacen falta

    S > 4 × ln(edad × M_s) ≈ 4 × 138 ≈ 550.

**Paso 3. El umbral.** Lejos del origen la energía baja como −(λ/4) x⁴. Sin monte, S = 8π² ÷ 3λ. Por tanto:

- λ menor que 0,048: el vacío dura, haya monte o no;
- λ mayor: decide el monte.

**Paso 4. El número de 73.** Con 1/α = 32, la dirección más empinada con neutros da λ = 0,048. *Justo en el borde:* S = 545 contra 550. Con campos cargados encendidos a la vez, 0,055 y S = 479.

**Paso 5. Dónde está el túnel.** El monte sube la acción, salvo para campos muy grandes. Acción mínima con neutros, según la altura máxima del campo:

| altura máxima, en M_s | S |
|---:|---:|
| 1 | 2400 |
| 2 | 900 |
| 4 | 660 |
| 8 | 590 |

*El túnel peligroso vive en campos mayores que la escala de la cuerda.* Ahí esta fórmula ya no vale: entre los dos campos se cruza un estado de la cuerda con masa 0,58 M_s, y hay que tratarlo como un campo más.

**Paso 6. Entonces, ¿dura o no?** No lo sé, y lo digo así: donde la cuenta vale, no hay caída rápida desde el origen; donde podría haberla, la cuenta no vale.

**Paso 7. Una condición que sí sale.** La cuerda enciende sus neutros, y eso rebaja el monte. El vacío dura solo si esos neutros se paran antes de φ² ≈ 0,13 M_s². El monte desaparece en 0,21. *Nada conocido los para:* es lo que falta.

**Paso 8. La sorpresa.** Al poner todos los frenos he visto que mi prueba de parejas era demasiado dura. Suponía que un escalar suelto de muchas componentes cae entero, con el freno repartido. Pero solo unas pocas componentes sienten el empujón. Con cada una en su sitio:

| cuerda | parejas que «caían» | caen de verdad |
|---|---:|---:|
| 4:1 | 64 | 0 |
| 6:1 | 64 | 0 |
| 11:6 | 8 | 0 |
| 14:1 | 24 | 0 |
| 13:3 | 36 en build-noright | 0 |
| 1:8 | 72 | sí, varias |
| 73 | 24 | 24 |

Las parejas cuentan las dos manos.

**Paso 9. Qué decisión permite tomar.**

- **13:3** es ahora la mejor colocada: sin fuerza de la derecha, no cae a cuarto orden, y lo primero que enciende es neutro.
- **4:1** tiene las tres familias juntas y no cae. Ningún escalar suyo con color, fuerza débil o carga empieza negativo. Lo primero que enciende es oculto. Su defecto: nada rompe su SU(6), que contiene el color.
- **73** sigue fuera como base, pero por otra razón: enciende antes Higgs o color que neutros.

## 1. La cuerda 73 (`numerical`, a partir de K de árbol y masas de la regla de signos)

Corrección de unidades: la masa² de los sueltos es +0,080 **g²** M_s². Con 1/α = 32, g² = 0,39 y sale 0,031 M_s². El tamaño φ² = 0,21 M_s² no cambia.

**Todos los frenos.** V = g² Σ Aᵢⱼ Xᵢ Xⱼ, con Xᵢ = |φᵢ|², 306 campos ordinarios y 32 sueltos. Busco el mayor f = −mínimo con Σ X = 1.

| campos | f | g² S sin masas | S, 1/α = 20 | 25 | 32 | 40 |
|---|---:|---:|---:|---:|---:|---:|
| una pareja | 0,094 | 281 | 447 | 558 | 715 | 894 |
| neutros y sueltos | 0,123 | 214 | 341 | 426 | 545 | 681 |
| todos | 0,140 | 188 | 300 | 374 | 479 | 599 |

- Son el máximo de 300 arranques al azar, no una cota cerrada.
- A árbol, S = s/g² *exacto*: el acoplo solo entra ahí.
- 1/α = 32 es elegido. El borde de 550 se cruza, para neutros, en 1/α = 32,3.

**Con masas y tope.** Minimizo T²/4|W| sobre perfiles esféricos de dos campos, con los dos por debajo del tope x. Pongo a cero las masas negativas de los campos ordinarios.

| tope x en M_s | neutros: S con 1/α = 32 | todos: S con 1/α = 32 |
|---:|---:|---:|
| 0,9 | 3340 | – |
| 1 | 2380 | 1450 |
| 2 | 900 | 720 |
| 4 | 660 | 560 |
| 8 | 590 | 510 |
| 20 | 560 | – |

- *Qué acota:* es cota superior de la acción entre túneles que caben bajo el tope, porque fijo la dirección. Una dirección curva podría bajarla.
- *Control:* sin masas el programa da 214,7 contra 214,1, y 282,7 contra 280,7.

**Con los neutros encendidos.** Dirección propia de 73, K = −0,375, campo quieto en |φ|² = P₀:

| P₀, en M_s² | S, 1/α = 20 | 32 | 40 |
|---:|---:|---:|---:|
| 0 | 1940 | 3110 | 3880 |
| 0,107 | 490 | 790 | 990 |
| 0,128 | 370 | 600 | 750 |
| 0,139 | 320 | 510 | 640 |
| 0,171 | 170 | 270 | 340 |
| 0,207 | 30 | 46 | 58 |

P₀ máximo: cerca de 0,10, 0,13 y 0,15. Si el freno propio del suelto se reparte, q = 1/4, baja a 0,12 con 1/α = 32. Son cotas de P₀ *por arriba*: otras direcciones pueden pedir menos. Aquí el túnel vive a alturas de M_s o menos. Con el tope en 1 en vez de 2, S cambia poco.

## 2. Validez, y el estado que causa K = −1,375

- **El estado.** Los sueltos del cajón 3 y los seis neutros del cajón 4 se juntan en un estado del cajón 7 o 1, a nivel 1/12. Su masa² es 4/12 = 1/3 M_s², o sea 0,58 M_s. Los dos lados de la cuerda, izquierdo y derecho, tienen ese nivel: es un estado real. `numerical`
- **La regla en los casos negativos de 73.** Sea L el nivel del estado más ligero que se cruza. K = −(1 − L)/2 o −3(1 − L)/2. Sale −11/8 con L = 1/12, −9/8 con L = 1/4, y −1/3, −7/24 y −1/4 con L = 1/3, 5/12 y 1/2. `numerical`; no la he deducido, y en 1:8 hay valores que no la siguen, como −1,241
- **Como condición sobre V:** ningún neutro p con p · p_χ = ±(1 − L) y L pequeño. En 73, ±11/12. No he filtrado las 113.
- **Hasta dónde vale el cuarto orden.** Los campos entran como gφ. Hace falta (g x)² por debajo de 1/3, o sea, x por debajo de 0,9 M_s con 1/α = 32 y de 0,7 con 20. `heuristic`
- **Conclusión.** Bajo ese límite, S es de 1450 o más desde el origen. Por encima, *el cálculo no decide*. El estado intercambiado gana masa cuando los campos crecen, y eso debilita el choque: mi apuesta es que la acción real es mayor. `conjecture`
- **Qué decidiría.** Poner ese estado como campo propio, con su masa y sus choques, en vez de dentro de K. Es un rebote de tres campos.

## 3. La corrección de la prueba de parejas

La prueba de build-choose comparaba K de *la peor componente* con −√(2q), y tomaba q del suelto repartido entre *todas* sus componentes. Las dos cosas a la vez son imposibles si K cambia de una componente a otra. Con la matriz A entera:

- 4:1, 6:1, 11:6 y 14:1: 160 parejas bajo el límite, y las 160 aguantan, con f entre −0,021 y −0,063.
- 13:3: con mi cuenta de q, ninguna pareja pasa el límite.
- Después busqué con todos los campos a la vez: el mayor f es 0 en las cinco, como debe ser con direcciones planas. Las direcciones D = F = 0 las cerró build-nofall para 11:6 y 14:1, y build-noright para las otras tres.
- *Control:* la misma búsqueda encuentra la caída de 73, 112 y 1:8.

**Qué no cambia.** Las 147 cuerdas de orden seis tienen todas una dirección *plana* que cae, y eso no usa q. Sus números de parejas sí son una cota por exceso. Los «ninguna pareja cae» de 10:19, 9:18, 8:20 y 15:1 siguen: la prueba era más dura, no más blanda.

**Qué cae.** La frase de build-noright «las 48 con familias juntas caen todas» deja de valer: 4:1 y 6:1 no caen a cuarto orden. *Pedir las familias juntas no choca con no caer.*

## 4. ¿Qué cuerdas cambian de estado?

Apartadas por la caída, y cuyo grupo más bajo es neutro:

| cuerda | sueltos ya negativos | su propio camino los hunde | estado |
|---|---|---|---|
| **13:3** | no; el menor, 0,000 | no | **abierta, pasa a candidata** |
| 13:0 | no; +0,072 | sí, K = −0,66; aguanta hasta 0,11 | sigue fuera |
| 13:2 | sí, −0,044 | sí, −0,79 | sigue fuera; sin top |
| 13:4 | sí, −0,016 | sí, −0,63 | sigue fuera |
| 10:4 | sí, −0,070 | no los sube | sigue fuera |
| 16:13 | sí, −0,042 | no los sube | sigue fuera |
| 16:14 | sí, −0,031 | no los sube | sigue fuera |
| las de orden seis tipo 11, 32 y 38 | sí, −0,019 a −0,036 | sí | siguen fuera |

Las que solo caían por parejas:

| cuerda | primero se enciende | estado |
|---|---|---|
| **4:1** | 28 de SU(8) con neutros, −0,015 | **abierta** |
| 6:1 | sin decidir, −0,008, con color | abierta, con aviso |
| 11:6 | color, −0,023; sueltos ya en −0,025 | sigue fuera |
| 14:1 | no mirado; ochos con fuerza débil | sigue fuera, por build-nofall |

Otras razones, además de la caída: 73, Higgs o color primero; 112, carga eléctrica; 12 de orden seis, color; 31, Higgs; las 92 con fuerza de la derecha, freno positivo. *No cambian.*

**4:1 en corto** (`numerical`, regla de signos): SU(6) × SU(2) × SU(3) y SU(8) ocultas × cuatro SU(2). Masa² de todo lo que lleva color, +0,014 a +0,017; débil, +0,014; eléctrico, +0,017. Los Higgs también son positivos: la fuerza débil no se rompe a esa escala, pero falta saber qué la rompe después. Un 28 encendido debería conservar par o impar en los ochos. `symbolic` en build-nofall

## 5. Límites

- Potencial de árbol a cuarto orden; masas de un lazo, por la regla de signos, error de 0,004 a 0,018. 4:1 y 13:3 piden masas exactas: en 13:3 un suelto está justo en cero.
- La matriz A usa |φᵢ|², campos con carga definida. No he cubierto fases relativas entre productos.
- «No cae» con muchos campos es una búsqueda con 24 a 60 arranques, no un certificado.
- Sin gravedad. Con φ de varias M_s también contaría.
- Sin temperatura ni inflación: solo el túnel en frío.
- S necesaria, 550, con unas decenas de error. Por eso λ = 0,048 es «en el borde», no «pasa» ni «falla».

**Elegido:** 1/α = 32, la cuerda, el sitio de nuestras fuerzas. **Reproducido aquí:** nada nuevo medido.

## 6. Títulos propuestos

- **R18526** El vacío dura más que el universo si g² f < 0,048, con f la mayor pendiente de cuarto orden. `symbolic`, con el volumen `heuristic`
- **R18527** En 73, f = 0,123 con neutros: S = 545 sin masas a 1/α = 32. `numerical`
- **R18528** En 73, todo túnel encontrado desde el origen con campos menores que M_s tiene S de 1450 o más; los de S menor que 550 viven fuera del cuarto orden. `numerical`, direcciones fijas
- **R18529** En 73, el vacío dura solo si sus neutros se paran antes de φ² ≈ 0,13 M_s². `numerical`, dos campos
- **R18620** El límite K < −√(2q) con el freno repartido no implica caída si K cambia entre componentes. `symbolic`; 160 casos `numerical`
- **R18621** 4:1, 6:1, 11:6, 13:3 y 14:1 no tienen caída hallada a cuarto orden. `numerical`, búsqueda
- **R18622** El choque K = −1,375 de 73 viene de un estado de los cajones 1 o 7 con masa² = M_s²/3. `numerical`

R18623 a R18629 quedan libres.

## 7. Siguiente paso exacto

Masas exactas de 13:3, sobre todo del suelto que la regla pone en cero, y seguir su descenso neutro con todos los campos sueltos hasta ver dónde se para. Decide si 13:3 pasa a ser la cuerda base. Después, lo mismo con 4:1 y una pregunta: qué rompe su SU(6).

## 8. Líneas para el mapa

- 13:3 · **candidata** · sin fuerza de la derecha, no cae a cuarto orden, primero neutros; faltan masas exactas y fuerzas
- 4:1 · **abierta** · familias juntas, no cae, nada con color negativo; falta quien rompa SU(6)
- 6:1 · abierta, con aviso · no cae; color quizá primero
- 73 · apartada como base · enciende Higgs o color; su vida ante la caída, sin decidir
- 11:6 y 14:1 · apartadas · no por caer, sino por color y por los ochos

## A. A mano, antes de los números

**A1. El potencial, con g a la vista.** M_s² = 1/α'. Campos complejos canónicos. φ es el conjunto de neutros, con pesos uᵢ que suman 1, y χ el escalar suelto:

    V = g² [ μ |χ|² + K |χ|² |φ|² + q |χ|⁴ + p |φ|⁴ ]

- μ es la masa² de χ por un lazo, en unidades de g² M_s². *La masa² de 73 es, pues, 0,080 g² M_s², no 0,080 M_s².*
- p es el freno de φ: 1/2 para un campo solo, 0 en una dirección plana.
- K, q y p salen a nivel árbol. Por eso g² es factor común, y el tamaño en que χ se vuelve negativo, φ² = μ/|K|, no depende de g. `symbolic`

**A2. La dirección más empinada.** Sea R² = |φ|² + |χ|², y s la parte de χ. El campo real canónico es x = √2 R. Entonces V = −(λ/4) x⁴ + (m²/2) x², con

    λ = g² f,   f = máximo en s de [ |K| s(1 − s) − q s² − p (1 − s)² ],   m² = g² μ s

- en dirección plana (p = 0): f = K² / 4(|K| + q);
- f > 0 exactamente cuando |K| > 2√(pq), que con p = 1/2 es el límite √(2q) de la prueba de la caída. `symbolic`

**A3. La acción sin masas.** x(r) = x₀ / (1 + λ x₀² r²/8) da S = 8π²/(3λ) para cualquier x₀. `literature`, Fubini y Lipatov; no he abierto los artículos, lo compruebo por sustitución en el programa

**A4. Dos cotas.** Para un perfil cualquiera, sea T la parte de gradientes y W la integral de V. Al cambiar el tamaño por a, S = a² T + a⁴ W. Si W < 0, el punto estacionario da

    S = T² / (4 |W|)

- *Por arriba:* la acción del rebote es el mínimo de T²/4|W|. Cualquier perfil de prueba da una cota superior de S, o sea, una vida como mucho así de larga.
- *Por abajo:* si V ≥ −(λ/4)|x|⁴ en todas las direcciones, con λ la mayor de todas, |W| solo puede ser menor que sin masas. Entonces S ≥ 8π²/(3λ). Vale para el potencial de cuarto orden entero, no fuera de él. `symbolic`

**A5. Qué hacen las masas positivas.** Suman a W un término positivo. En un perfil de altura x₀, el aumento relativo de S es del orden de 12 (m²/λ)(L/x₀²), con L un logaritmo de orden 1 a 3. La acción baja hacia 8π²/3λ solo si x₀ → ∞. *El rebote se va a campos grandes.* Ahí el cuarto orden deja de valer. Por tanto hay que calcular S(x₀): la acción mínima con campos que no pasan de x₀. `heuristic` en el tamaño, exacto en el sentido

**A6. La acción necesaria.** La desintegración esperada en el volumen observado es (M_s/H₀)⁴ e^(−S), salvo un factor. Así S > 4 ln(M_s/H₀). En la cuerda heterótica M_s = g M_Pl/2, con M_Pl = 2,4 · 10¹⁸ GeV reducida. Con g ≈ 0,63, M_s ≈ 7,6 · 10¹⁷ GeV, y H₀ = 1,4 · 10⁻⁴² GeV:

    ln(M_s/H₀) ≈ 138,   S necesaria ≈ 4 · 138 ≈ 550

El factor de delante cambia esto en unas pocas decenas como mucho. `heuristic`

**A7. El umbral, antes de mirar 73.**

    λ < 8π² / (3 · 550) = 0,048,   o sea   g² f < 0,048

| 1/α | g² = 4πα | f máximo | |K| máximo en dirección plana, q = 1/4 |
|---:|---:|---:|---:|
| 20 | 0,628 | 0,076 | 0,47 |
| 25 | 0,503 | 0,095 | 0,55 |
| 32 | 0,393 | 0,122 | 0,67 |
| 40 | 0,314 | 0,152 | 0,80 |

Por debajo de ese f, el vacío del origen dura más que el universo *sea cual sea la masa*. Por encima, decide S(x₀), y hay que mirar a qué campo vive el rebote.

**A8. Cuándo vale el cuarto orden.** A nivel árbol los campos entran siempre como gφ/M_s. El sexto orden, comparado con el cuarto, es del tamaño de g²φ²/M², con M la masa de los estados pesados que se intercambian, en unidades de M_s. Hace falta g² x₀² bastante menor que M². `heuristic`

**A9. El vacío no está en el origen.** Si los neutros están encendidos con |φ|² = P₀, la masa² de χ baja a g²(μ − |K|P₀) y aparece un término cúbico. En cuatro dimensiones, con un cúbico, S cae a cero cuando P₀ llega a μ/|K|, y el rebote vive en campos pequeños. *Cerca del borde la cuenta de cuarto orden sí decide.* Espero un P₀ máximo algo menor que μ/|K|.
