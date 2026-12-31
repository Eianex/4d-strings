**Qué se ha construido:** la amplitud de un lazo de D20 completa en el punto sin campos encendidos: la energía del vacío y la masa cuántica de *todos* sus escalares, girados incluidos, con una sola fórmula exacta.
**Qué predicción cambia:** los escalares de color (6,1,1) pesan unos 10¹⁷ GeV y con signo bueno, luego no rompen el protón. Los 14 Higgs salen todos con signo negativo, el que rompe la fuerza débil. **El punto de 48 campos de build-nolock baja de categoría: su fallo no es 0,12 sino 0,8.** D20 sigue viva en otro punto, el de 42 campos, con fallo 0,1 a 0,2 y D = 0 en todas las direcciones.
**Qué es nuevo y qué es comprobación:** nuevo, la masa exacta de los escalares girados, los signos y el resultado de que cuatro cuerdas distintas tienen la misma energía de vacío. Comprobación: el fallo del punto de 42, que build-fam20 calculó antes con todos los productos; la invariancia, la cuenta de estados sin masa y el término D de una U(1) anómala, que sale con su número conocido al 0,1 %.

# build-loop20: ¿aguanta D20 su primera corrección cuántica?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18235 a R18249 y R18290 a R18299, solo propuestas. Un autor, sin lector, un lazo. La sección A se subió antes de calcular (8e1a278a) y no se ha tocado.

**Retiro lo que decía la versión anterior de este informe (38aaa799):** que el punto de 48 campos muere, con 1,8 o más, y que el de 42 falla por 0,41 a 0,47. Mi programa cortaba productos. build-fam20 lo vio; la explicación está en la sección 4.

## Para el propietario

**Paso 1. La pregunta.** Sin supercompañeras, el vacío pesa y los escalares reciben masa cuántica. Si un escalar de color la recibe con signo negativo, el color se rompe y la cuerda muere. Había que calcularlo.

**Paso 2. Por qué se puede calcular.** El giro de D20 equivale a un desplazamiento de una red. Así la cuerda entera es una suma sobre vectores de una red, con signos. Un escalar es una onda e^(ip·X), también los girados. *Su masa es una integral que se hace sin aproximar.*

**Paso 3. La prueba de que la fórmula es buena.** La he aplicado antes a la cuerda madre, con supercompañeras. Ahí la masa solo puede venir de una carga especial, la anómala, con un número conocido:

    m² = g² · carga ÷ (96 π²) · M_s²

Sale ese número al 0,1 %, para escalares de tres tipos de sector y sin ajustar nada.

**Paso 4. La energía del vacío.** V = −0,0247 M_s⁴, negativa. M50 daba +0,116. Cuatro cuerdas con fuerzas distintas (8:0, 9:0, 10:0 y 11:0) dan *exactamente la misma*. Una hermana, 10:19, la da positiva: +0,008. El dilatón no está quieto: con V negativa empuja hacia acoplamiento más fuerte.

**Paso 5. Los escalares.** En unidades de g² M_s²:

| Escalares | Cuántos | m² | Signo |
|---|---:|---:|---|
| de color, (6,1,1) | 14 | 0,036 a 0,077 | **todos positivos** |
| ochos de SU(8) | 8 | 0,088 | todos positivos |
| Higgs, (1,2,2) | 14 | −0,006 a −0,048 | **todos negativos** |
| los que rompen la fuerza derecha, (4,1,2) | 5 | −0,034; 0,008; 0,034 | uno negativo |
| con color y fuerza débil, (4,2,1) | 7 | −0,016 a 0,035 | dos negativos y dos compatibles con cero |
| S, el 28 que rompe SU(8) en build-end8 | 1 | 0,034 | positivo: *no se enciende solo* |

Son unos 10¹⁷ GeV: siete veces menos que M_s, y no 20 a 50 como estimé a mano. *Que los Higgs salgan negativos y los (6,1,1) positivos no lo he elegido yo.*

**Paso 6. El peligro.** Son los (4,2,1). Llevan color. En el punto vacío dos salen negativos, −0,0155, y otros dos tan cerca de cero que su signo no está decidido. Al encender campos, las cargas U(1) desplazan estas masas en una cantidad del mismo tamaño. He comprobado que existe un desplazamiento que deja positivos los tres que no encuentran pareja. La única pareja que ningún desplazamiento puede mover es la que está en cero, dentro del error, y además recibe masa a nivel árbol con tres campos. **No está probado que el desplazamiento sea ese: D20 no muere por aquí, pero tampoco está a salvo.** Mi regla de A4 olvidaba este efecto; aplicada a la letra, la habría matado.

**Paso 7. Un error mío que cambia las fuerzas.** En build-nolock dejé que un campo o su conjugado diera masa a los fermiones. No vale a nivel árbol: D20 hereda los choques de una cuerda con supercompañeras, y ahí solo entra el campo, no el conjugado. Las otras masas llegan con un lazo, unas 400 veces menores. Rehechas las cuentas, con los escalares en su masa calculada:

| Punto | Fallo en build-nolock | Fallo ahora | M_R en GeV |
|---|---:|---:|---:|
| 10:0, 42 campos | 1,1 | **0,10 a 0,21** | 2,5 a 3 · 10¹³ |
| 10:0, 48 campos, el de build-nolock | 0,12 | 0,8 | 3 a 6 · 10¹¹ |
| 10:0, 46 campos | 0,64 | 0,82 a 0,86 | 2 a 2,5 · 10¹³ |
| 9:0, 45 campos | — | 0,11 a 0,16 | 1,6 a 2,5 · 10¹³ |

El de 42 pasa todo a la vez: un solo top, solo nuestras fuerzas y SU(8), y ninguna pareja por debajo de 1 TeV. *Pero build-fam20 ha visto que ahí el charm sale un millón de veces ligero.* Las fuerzas cierran; las masas de las familias, no.

**Paso 8. ¿Elige el lazo los campos encendidos?** No. De los 42, solo 8 tienen signo negativo. Su media es +0,033: *el lazo los empuja a apagarse*. Solo hay una pareja de campos, con −0,0435 cada uno, que el lazo enciende por sí solo, y está dentro de los 42. **La regla de orden tres sigue siendo una elección.**

**Qué puerta se cierra.** El protón por los (6,1,1). Siguen abiertas: la energía del vacío y el dilatón, qué enciende los campos, el color de los (4,2,1), y el ajuste del Higgs, de una parte en 10²⁹.

## 1. La función de partición (`numerical`; construcción `symbolic`)

`build_loop20.py energy`. E8 se escribe con 8 sumas de una dimensión, E6 con 5 + 1, SO(8) con 4. La suma recorre 24 sectores y 24 caracteres.

- Z(τ), Z(τ + 1) y Z(−1/τ) coinciden en las 11 cifras impresas. La madre da 0.
- τ₂ veces la media de Z tiende a 80: sale 133,4; 86,9; 80,5 en τ₂ = 2, 3, 4. Esperado: 968 − 888 = 80.
- I hasta τ₂ = 4: 74,4345 con 216 puntos y 74,4364 con 440. La cola añade 2,50. **I = 76,94 ± 0,01; V = −0,02468 M_s⁴**.
- En la escala de Einstein, V = −0,0247 g⁴ M_P⁴/16. Su pendiente es fija: d ln|V| / dφ = 2√2 por M_P, con φ el dilatón normalizado. Con g² = 0,37, V ≈ −2 · 10⁻⁴ M_P⁴: *cambia en unas 70 unidades de Planck de tiempo*.

**Cuerdas con la misma Z** (`same`, dos valores de τ):

| Cuerdas | Bosones − fermiones | V en M_s⁴ |
|---|---:|---:|
| 8:0, 9:0, 10:0, 11:0 | +80 | −0,0247 |
| 9:18, 10:19 | −176 | +0,0083 |
| 14:0, 15:0 | +96 | no calculada |

8:0 tiene otro grupo, 512 fermiones y 888 escalares, y aun así la misma Z. Lo entiendo como en E8 × E8 y SO(32): la invariancia deja muy pocas funciones posibles. *No lo he demostrado.*

## 2. La masa de un escalar (`symbolic` la fórmula, `numerical` los valores)

- *Supercorriente en la red desplazada* (`right`). Hay que hallar, en E6, el toro sobre el que el desplazamiento ρ/6 actúa como el giro. Sale por mínimos, con 14, 14 y 12 raíces por plano.
- **Control fuerte.** Para los 764 escalares la norma del vértice es 1 y su vector medio 0, girados incluidos. Es lo que exige la supersimetría de la hoja de la cuerda, y no se ha impuesto.
- *Cuerda madre* (`test`): la parte principal es 0 dentro del error de la malla (0,1 de 420); el contacto da I'' = 13,15 · |p·t|. Lo exacto es 4π²/3 = 13,16.
- *D20* (`masses`): 85 multipletes, 5100 puntos.

**Precisión** (orden `fine`). Muevo una sola cosa cada vez en diez multipletes.

| Escalar | Tabla | Malla de z más fina | Cola en 2,5 | Cola en 3,5 | Estimación final |
|---|---:|---:|---:|---:|---:|
| Higgs 254 | −0,0480 | −0,0476 | −0,0492 | −0,0474 | −0,046 |
| Higgs 327 | −0,0058 | −0,0051 | −0,0070 | −0,0052 | −0,003 |
| (4,1,2) 227 | −0,0339 | −0,0337 | −0,0354 | −0,0332 | −0,032 |
| (4,1,2) 440 | 0,0083 | 0,0088 | 0,0066 | 0,0091 | 0,011 |
| (4,2,1) 18 | −0,0155 | −0,0153 | −0,0148 | −0,0156 | −0,015 |
| **(4,2,1) 471** | **−0,0025** | −0,0019 | −0,0040 | −0,0017 | **0,000 ± 0,001** |
| (6,1,1) 443 | 0,0361 | 0,0364 | 0,0363 | 0,0362 | 0,037 |
| S, el 28 | 0,0339 | 0,0348 | 0,0335 | 0,0342 | 0,036 |

- La malla de τ no cambia nada: 0,0000 en los diez.
- La última columna extrapola la malla de z como 1/n² y la cola como una serie geométrica. `heuristic`, error de unos 0,001.
- **Los signos aguantan, salvo el de la pareja 471: es compatible con cero.**
- *Un aviso para quien repita esto.* Con la cola en 4 y un paso de 0,002 cerca de z = 0 salen números falsos, cuatro veces mayores: e^(8π) por el redondeo, dividido por el paso al cuadrado. Me pasó, y lo reconocí porque el resultado cambiaba con el paso. En la cola 3 cambia menos de un 1 %.

**Lo que no cubre.** Cuando dos escalares comparten todas las cargas de la izquierda puede haber mezcla entre ellos; solo calculo la diagonal.

## 3. El color al encender campos

Pares a nivel árbol entre escalares, con los choques heredados (`color`), y desplazamiento por las U(1) (`shift`):

- (4,2,1): cinco de una mano y dos de la contraria. *Siempre quedan al menos tres sin pareja, en cualquier punto*.
- En el punto de 42, los sin pareja son los dos de −0,0155 y uno mezclado con la pareja que está en cero.
- Con desplazamientos libres, los cinco de una mano pueden ser positivos a la vez. La única obstrucción sería la pareja 471 de cargas opuestas: −0,0025 en la tabla, 0,000 ± 0,001 al extrapolar. Además se une con tres campos.
- El desplazamiento real lo fija el potencial con los campos encendidos. No está resuelto. `conjecture` que sea el bueno.

## 4. Fuerzas y masas con los choques heredados

*Por qué se heredan* (`symbolic`). Todos los escalares salvo los ochos, y todos los fermiones salvo los ochos, forman la parte sin girar de una cuerda con supercompañeras dividida por W · (−1)^F. Los choques de árbol entre estados sin girar son los de esa cuerda. Entonces una masa de dos fermiones de materia usa solo campos de una mano. Los 102 fermiones que son compañeros de las fuerzas separadas se unen a la materia con un campo conjugado.

Las masas prohibidas por eso llegan con un lazo. Uso el factor g²/16π² = 0,0023 (`heuristic`). Sin ellas, en el punto de 48 queda alguna pareja sin masa.

*Escalares:* con sus masas calculadas empujan 1/α en 2,0; 3,6 y 1,9 (en 9:0: 2,3; 3,6 y 2,0).

**El desacuerdo con build-fam20, resuelto.** Ellos daban 0,10 a 0,23 en el punto de 42; yo, 0,41 a 0,47.

1. *La causa.* Cuando una masa lleva uno o dos campos que rompen, mi búsqueda solo añadía hasta **dos** campos grandes. El producto que falta lleva tres.
2. *La prueba.* He alargado mi búsqueda a cuatro, sin usar su programa. En el punto de 42 salen sus números exactos, 0,21 y 0,10, y las mismas masas: las dos parejas d más ligeras pasan de 3 · 10⁵ a 3 · 10⁷ GeV con x = 0,3. **Tenían razón ellos.**
3. *El resto.* En el de 48 me sale 0,80 y 0,79; a ellos, 0,67 y 0,73. Quedan dos diferencias que conozco: en los términos de un lazo ellos cuentan como cinco campos los productos de tres o cuatro (su d más ligero sale 5 · 10³ GeV y el mío 6 · 10⁴), y yo prefiero menos campos que rompen. El valor común es **0,7 a 0,8**. No he comprobado término a término que no haya otra diferencia.

**Con todos los productos** (`numerical`; x = 0,3 / x = 0,6):

| Punto | Campos | Parejas que difieren en una raíz | Fallo | Top |
|---|---:|---:|---:|---|
| 10:0, tipo 42 | 42 | 7 | 0,21 / 0,10 | uno |
| **el mismo, D = 0 en todas las direcciones** | **35** | **0** | **0,21 / 0,10** | uno |
| 10:0, tipo 48 | 48 | 23 | 0,80 / 0,79 | uno |
| el mismo, los 31 de build-end8, sin S | 31 | 0 | 0,73 / 0,76 | uno |
| 10:0, tipo 46 | 46 | 7 | 0,86 / 0,82 | uno |
| 10:0, tipo 40 | 40 | — | 2,04 / 0,34 | *ninguno con x = 0,6: muere* |
| 9:0, tipo 45 | 45 | 15 | 0,11 / 0,16 | uno |
| el mismo, D = 0 en todas las direcciones | 30 | 0 | 0,18 / 0,05 | uno |
| 9:0, tipo 54 | 54 | 39 | 0,93 / 0,74 | uno |
| el mismo, D = 0 en todas las direcciones | 28 | 0 | 0,52 / 0,24 | uno |
| 9:0, tipo 50 | 50 | 33 | 1,29 / 0,84 | uno |
| 9:0, tipo 46 de build-nolock | 46 | — | 0,86 / 0,70 | uno |

- *D = 0 fuera de la diagonal* (orden `clean`): dos campos con la misma etiqueta derecha que difieren en una raíz pueden dar un D que la cuenta diagonal no ve. Quito campos hasta que no queda ninguna pareja. **El punto de 42 pierde siete campos y no cambia nada.** Es suficiente, no necesario.
- Los 31 campos dan 0,54 en build-end8 y 0,73 a 0,76 aquí. Allí los conjugados entraban a nivel árbol y S estaba encendido.
- **Lo que no he rehecho.** La primera pasada por los 53 tipos de 10:0 y los de 9:0 se hizo con los productos cortados. Solo he repetido los puntos de esta tabla. *Un tipo descartado allí podría cerrar ahora.*

**El campo S (28 de SU(8)).** m² = +0,034 g² M_s² (campos 67, 70, 78 y 87), unos 8 · 10¹⁶ GeV. *S no se enciende solo.* Lleva carga bajo la U(1) anómala, así que un desplazamiento D puede bajarlo, pero tendría que casi anular 0,034. La salida de build-end8 sigue siendo una elección. El fermión 70 sí está contado: Z se suma sobre la red entera y su límite, 80, es el del espectro completo.

**9:0, la gemela.** Misma energía de vacío. Escalares: 212 negativos de 764. Los 14 Higgs también salen negativos (−0,014 a −0,062) y S positivo (0,034). **Pero uno de sus (6,1,1), con su conjugado, sale negativo: −0,0057.** Ese encuentra pareja a nivel árbol con dos campos, así que no la mata; *9:0 queda peor que D20 en el color*. Sus (4,2,1): cuatro negativos de siete, y otra vez tres sin pareja como mínimo.

## 5. Protón y Higgs (`heuristic`)

- *Protón.* Un (6,1,1) de 9 · 10¹⁶ a 1,2 · 10¹⁷ GeV con choques de tamaño g queda más de diez veces por encima de los 10¹⁶ GeV que pide el límite. La vida sale al menos 10⁴ veces mayor que ese límite. Las U(1) pueden desplazar esta masa; solo peligra si casi la anulan.
- *Higgs.* |m²| va de (4 · 10¹⁶ GeV)² a (10¹⁷ GeV)². Dejarlo en 100 GeV pide una cancelación de una parte en 10²⁹.
- *M_R.* El campo que rompe la fuerza derecha tiene el signo bueno, pero su tamaño natural es 10¹⁷ GeV y las fuerzas piden 3 · 10¹³: otra cancelación, de una parte en 10⁷.

## 6. Límites

- Las masas valen en el punto sin campos. Con x de 0,3 a 0,6 cambian en una fracción que no controlo.
- La cuerda no está en un mínimo: hay energía de vacío y el dilatón rueda. Las masas son a dilatón fijo.
- La integral de 1/|z|⁴ se define por continuación analítica. La he comprobado contra un cambio de radio y contra la U(1) anómala.
- El factor 0,0023 de las masas de un lazo es una estimación. Las fuerzas del punto de 42 no se han probado con otros valores de ese factor.
- Frase de la lista de 32 que rompe: la supersimetría del espacio y el tiempo.

## 7. Títulos propuestos para el registro

- **R18235** (`numerical`): energía de vacío a un lazo de D20, V = −0,0247 M_s⁴, igual en 8:0, 9:0, 10:0 y 11:0.
- **R18236** (`symbolic` + `numerical`): masa a un lazo de cualquier escalar, girado o no, de una cuerda cuyo giro es un desplazamiento; reproduce el término D anómalo al 0,1 %.
- **R18237** (`numerical`): en D20, sin campos encendidos, los (6,1,1) tienen m² > 0, los 14 (1,2,2) m² < 0 y uno de los (4,1,2) m² < 0.
- **R18238** (`symbolic`): los choques de árbol de D20 se heredan de una cuerda con supercompañeras; corrige las masas de R18233.
- **R18239** (`numerical`): fuerzas con choques heredados y todos los productos hasta cuatro campos grandes: el punto de 42 cierra con 0,10 a 0,21, también con 35 campos y D = 0 en todas las direcciones; el de 48 (R18233) queda en 0,8. De acuerdo con R18276 de build-fam20.

**R18233 debe pasar a corregido.** Líneas para el mapa: D20, punto de 48 · apartado · fallo 0,8, no 0,12; no está muerto. D20, punto de 42 · vivo en las fuerzas · fallo 0,1 a 0,2, un top; falta el charm (build-fam20), qué enciende los campos y el color de los (4,2,1). 9:0, punto de 45 · vivo en las fuerzas · 0,11 a 0,16; un (6,1,1) negativo sin campos.

## 8. Siguiente paso exacto

Resolver el potencial de D20 en las direcciones de D = 0 del punto de 42: choques heredados de la cuerda con supercompañeras más las masas de un lazo de esta tabla. *Da el desplazamiento de las U(1) y decide si los tres (4,2,1) sin pareja salen positivos.*

## A. A mano, antes de calcular

### A1. Qué se puede calcular exactamente

En el punto sin campos encendidos, D20 es una red. El giro (1,1,2)/6 equivale a un desplazamiento ρ/6 de la red E6 de la derecha. Entonces toda la cuerda es una suma sobre estados con dos vectores: λ a la izquierda (22 números) y Λ a la derecha (6 de E6 y 4 de los fermiones). `symbolic`

- **Energía del vacío.** Z(τ) = τ₂⁻¹ η⁻²⁴ η̄⁻¹² Σ ± q^(λ²/2) q̄^(Λ²/2), con signo − para los fermiones. I = ∫ d²τ/τ₂² Z sobre la región fundamental. V = −(M_s/2π)⁴ I/2, con M_s² = 1/α'.
- **Control 1:** Z(−1/τ) = Z(τ) = Z(τ + 1).
- **Control 2:** para τ₂ grande, τ₂ Z tiende a bosones menos fermiones sin masa. Bosones: 764 escalares + 2 · (78 + 22) vectores + 4 (gravitón, dilatón, axión) = 968. Fermiones: 2 · 444 = 888. **Tiene que salir +80.**
- **Control 3:** sin la división, Z = 0.

### A2. La masa de los escalares

Un escalar es e^(ip·X) a la izquierda, con p² = 2, y una suma Σ c_P e^(iP·Y) a la derecha, con P² = 2 y Σ|c_P|² = 1. Esto vale también para los escalares *girados*, porque el giro es un desplazamiento. *No hacen falta correladores nuevos.*

La masa es la segunda derivada de V al encender el campo. Con φ = M_P ε:

    m² = − g² M_s² ÷ (128 π⁴) · I'',     I'' = ∫ d²τ/τ₂² · (τ₂/π²) ∫ d²z ⟨O(z) O*(0)⟩

El correlador es |θ₁'(0)/θ₁(z)|⁴ por la misma suma, con el factor e^(2πi(z p·λ − z̄ P·Λ)). La divergencia 1/|z|⁴ se quita por continuación analítica: ∫|℘ + Ĝ₂|² = −π²/τ₂. He comprobado a mano que esta regla da la derivada exacta cuando el campo es un simple cambio de radio. `symbolic`

Queda un término de contacto, de los dos trozos k·ψ. Es −4π³ ⟨p·λ (K,r)·Λ⟩, con (K,r) el vector de la derecha del escalar. Es el término D de una U(1) anómala.

**Control 4, el decisivo:** en la cuerda con supercompañeras la suma de todo tiene que ser proporcional a la carga del escalar bajo la U(1) anómala, y a nada más.

### A3. Universal o no

En teoría de campos, m² = (Λ²/16π²) · (3 g² C + acoplamientos entre escalares − 2 y²). La parte de g² depende solo de la representación. La parte de y² depende del escalar. *Aquí el número exacto las contiene todas, con el corte que pone la cuerda.*

**Tamaño.** g² = 4π/34 = 0,37, luego g²/16π² = 2 · 10⁻³. Entonces |m| es unas pocas centésimas de M_s: de 10¹⁶ a 3 · 10¹⁶ GeV. *Espero que los escalares no pesen en la cuerda sino 20 a 50 veces menos.*

### A4. Qué cambia al encender los 48

- Las masas de A2 valen en el punto vacío. Con los 48 encendidos la red ya no es una red, y no hay fórmula exacta.
- Un escalar de color puede recibir masa a nivel árbol de los campos encendidos. Los que vienen del sector sin signo heredan el potencial de la cuerda con supercompañeras, que es una suma de cuadrados: *esa parte es siempre positiva o cero*. Con x ≈ 0,6 vale cerca de M_s² y gana a un lazo.
- Mueren solo los que no la reciben. **Regla puesta ahora: D20 muere si un escalar de color tiene m² < 0 a un lazo y ningún producto de campos encendidos puede darle masa a nivel árbol.** Un (6,1,1) negativo en el punto vacío, sin más, no la mata: dice que el punto vacío no es el bueno.

### A5. La elección de los 48

La regla de orden tres elige 48 escalares de los 124 neutros. Si el lazo la explica, los 48 deben tener m² negativa, y los otros positiva. *No lo espero: el lazo depende de la representación y no sabe nada de una regla de orden tres.* Si salen signos mezclados, la regla sigue siendo una elección.

