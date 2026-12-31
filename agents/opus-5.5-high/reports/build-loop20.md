**Qué se ha construido:** la amplitud de un lazo de D20 completa en el punto sin campos encendidos: la energía del vacío y la masa cuántica de *todos* sus escalares, girados incluidos, con una sola fórmula exacta.
**Qué predicción cambia:** los escalares de color (6,1,1) pesan unos 10¹⁷ GeV y con signo bueno, luego no rompen el protón. Los 14 Higgs salen todos con signo negativo, el que rompe la fuerza débil. **El punto de 48 campos de build-nolock muere: su fallo no era 0,12 sino 1,8 o más.** D20 sigue viva en otro punto, con fallo 0,41.
**Qué es nuevo y qué es comprobación:** nuevo, la masa exacta de los escalares girados, los signos y el resultado de que cuatro cuerdas distintas tienen la misma energía de vacío. Comprobación: la invariancia, la cuenta de estados sin masa y el término D de una U(1) anómala, que sale con su número conocido al 0,1 %.

# build-loop20: ¿aguanta D20 su primera corrección cuántica?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18235 a R18249 y R18290 a R18299, solo propuestas. Un autor, sin lector, un lazo. La sección A se subió antes de calcular (8e1a278a) y no se ha tocado.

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
| ochos y 28 de SU(8) | 10 | 0,034 y 0,088 | todos positivos |
| Higgs, (1,2,2) | 14 | −0,006 a −0,048 | **todos negativos** |
| los que rompen la fuerza derecha, (4,1,2) | 5 | −0,034; 0,008; 0,034 | uno negativo |
| con color y fuerza débil, (4,2,1) | 7 | −0,016 a 0,035 | cuatro negativos |

Son unos 10¹⁷ GeV: siete veces menos que M_s, y no 20 a 50 como estimé a mano. *Que los Higgs salgan negativos y los (6,1,1) positivos no lo he elegido yo.*

**Paso 6. El peligro.** Son los (4,2,1). Llevan color, y cuatro salen negativos en el punto vacío. Al encender campos, las cargas U(1) desplazan estas masas en una cantidad del mismo tamaño. He comprobado que existe un desplazamiento que deja positivos los tres que no encuentran pareja. La pareja que ningún desplazamiento arregla (−0,0025) recibe masa a nivel árbol con tres campos. **No está probado que el desplazamiento sea ese: D20 no muere por aquí, pero tampoco está a salvo.** Mi regla de A4 olvidaba este efecto; aplicada a la letra, la habría matado.

**Paso 7. Un error mío que cambia las fuerzas.** En build-nolock dejé que un campo o su conjugado diera masa a los fermiones. No vale a nivel árbol: D20 hereda los choques de una cuerda con supercompañeras, y ahí solo entra el campo, no el conjugado. Las otras masas llegan con un lazo, unas 400 veces menores. Rehechas las cuentas, con los escalares en su masa calculada:

| Punto de 10:0 | Fallo antes | Fallo ahora | M_R en GeV |
|---|---:|---:|---:|
| 48 campos, el de build-nolock | 0,12 | **1,8 a 3,1: muere** | — |
| 42 campos | 1,1 | **0,41 a 0,47** | 2,5 a 4 · 10¹³ |
| 46 campos | 0,64 | 0,82 a 0,86 | 2 a 2,5 · 10¹³ |

El de 42 pasa todo a la vez: un solo top, solo nuestras fuerzas y SU(8), y ninguna pareja por debajo de 1 TeV.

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

*Malla más fina: en marcha.*

**Lo que no cubre.** Cuando dos escalares comparten todas las cargas de la izquierda puede haber mezcla entre ellos; solo calculo la diagonal.

## 3. El color al encender campos

Pares a nivel árbol entre escalares, con los choques heredados (`color`), y desplazamiento por las U(1) (`shift`):

- (4,2,1): cinco de una mano y dos de la contraria. *Siempre quedan al menos tres sin pareja, en cualquier punto*.
- En el punto de 42, los sin pareja son los dos de −0,0155 y uno mezclado con −0,0025.
- Con desplazamientos libres, los cinco de una mano pueden ser positivos a la vez. La única obstrucción es la pareja (−0,0025; −0,0025) de cargas opuestas, que se une con tres campos.
- El desplazamiento real lo fija el potencial con los campos encendidos. No está resuelto. `conjecture` que sea el bueno.

## 4. Fuerzas y masas con los choques heredados

*Por qué se heredan* (`symbolic`). Todos los escalares salvo los ochos, y todos los fermiones salvo los ochos, forman la parte sin girar de una cuerda con supercompañeras dividida por W · (−1)^F. Los choques de árbol entre estados sin girar son los de esa cuerda. Entonces una masa de dos fermiones de materia usa solo campos de una mano. Los 102 fermiones que son compañeros de las fuerzas separadas se unen a la materia con un campo conjugado.

Las masas prohibidas por eso llegan con un lazo. Uso el factor g²/16π² = 0,0023 (`heuristic`). Sin ellas, en el punto de 48 queda alguna pareja sin masa.

*Escalares:* con sus masas calculadas empujan 1/α en 2,0; 3,6 y 1,9. La diferencia mejora el fallo del punto de 48 en 0,3.

He rehecho las fuerzas en un punto, el de más campos, de cada uno de los 53 tipos de build-nolock con cota menor que 2. Bajan de 1 tres tipos: el de 42, el de 46 y uno de 40 (0,86, solo con x = 0,6).

*9:0: en marcha.*

## 5. Protón y Higgs (`heuristic`)

- *Protón.* Un (6,1,1) de 9 · 10¹⁶ a 1,2 · 10¹⁷ GeV con choques de tamaño g queda más de diez veces por encima de los 10¹⁶ GeV que pide el límite. La vida sale al menos 10⁴ veces mayor que ese límite. Las U(1) pueden desplazar esta masa; solo peligra si casi la anulan.
- *Higgs.* |m²| va de (4 · 10¹⁶ GeV)² a (10¹⁷ GeV)². Dejarlo en 100 GeV pide una cancelación de una parte en 10²⁹.
- *M_R.* El campo que rompe la fuerza derecha tiene el signo bueno, pero su tamaño natural es 10¹⁷ GeV y las fuerzas piden 3 · 10¹³: otra cancelación, de una parte en 10⁷.

## 6. Límites

- Las masas valen en el punto sin campos. Con x de 0,3 a 0,6 cambian en una fracción que no controlo.
- La cuerda no está en un mínimo: hay energía de vacío y el dilatón rueda. Las masas son a dilatón fijo.
- La integral de 1/|z|⁴ se define por continuación analítica. La he comprobado contra un cambio de radio y contra la U(1) anómala.
- El factor 0,0023 de las masas de un lazo es una estimación. Las fuerzas del punto de 42 no se han probado con otros valores.
- Frase de la lista de 32 que rompe: la supersimetría del espacio y el tiempo.

## 7. Títulos propuestos para el registro

- **R18235** (`numerical`): energía de vacío a un lazo de D20, V = −0,0247 M_s⁴, igual en 8:0, 9:0, 10:0 y 11:0.
- **R18236** (`symbolic` + `numerical`): masa a un lazo de cualquier escalar, girado o no, de una cuerda cuyo giro es un desplazamiento; reproduce el término D anómalo al 0,1 %.
- **R18237** (`numerical`): en D20, sin campos encendidos, los (6,1,1) tienen m² > 0, los 14 (1,2,2) m² < 0 y uno de los (4,1,2) m² < 0.
- **R18238** (`symbolic`): los choques de árbol de D20 se heredan de una cuerda con supercompañeras; corrige las masas de R18233.
- **R18239** (`numerical`): el punto de 48 campos (R18233) falla por 1,8 o más; el de 42 cierra con 0,41 a 0,47.

**R18233 debe pasar a corregido.** Líneas para el mapa: D20, punto de 48 · apartado · fuerzas, 1,8 o más con las masas corregidas. D20, punto de 42 · vivo con condiciones · fallo 0,41, un top; falta qué enciende los campos y el color de los (4,2,1).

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

