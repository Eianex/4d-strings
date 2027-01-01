# build-exact73: ¿qué campo se enciende primero en la cuerda 73?

**Qué se ha construido:** la masa exacta a un lazo de los 676 escalares de la cuerda 73, de orden doce.
**Qué cambia:** la 73 sale del origen con una *simetría exacta que cambia el color por la fuerza débil*. Todo Higgs tiene un gemelo con color de la misma masa. El origen no puede encender el Higgs y dejar el color entero por elección propia. Los neutros van detrás.
**Nuevo y comprobación:** nuevo, la simetría, las masas exactas y el error de la regla en orden doce. Comprobación: invariancia modular, la cuerda madre da cero, y los gemelos salen iguales en la integral.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18613 a R18619 y R18630 a R18631, solo propuestas. Un autor, sin lector. La sección A, escrita antes de calcular, queda al final sin tocar; *su predicción ha fallado* (apartado 4).

## Para el propietario, por pasos

**Paso 1. La pregunta.** Con todos los campos apagados, el vacío de la 73 no es estable. Unos campos tienen masa al cuadrado negativa y se encienden solos. Si el primero es el Higgs, se rompe la fuerza débil. Si lleva color, se rompe la fuerza de los quarks, y ese mundo no es el nuestro.

**Paso 2. Lo que no esperaba.** La cuerda sale de una operación t que se repite doce veces. Repetirla de siete en siete recorre los mismos doce pasos en otro orden. Así que t y t⁷ describen la misma cuerda. Pero al pasar de una a otra:

- el plano 1 y el plano 2 se cambian;
- la SU(3) del color y la SU(3) que contiene la fuerza débil se cambian.

*En el origen, color y débil son intercambiables.* Solo es un nombre cuál es cuál.

**Paso 3. Lo que implica.** Todo campo tiene un gemelo con los papeles cambiados y la misma masa exacta. No depende de la precisión del cálculo ni del número de lazos.

**Paso 4. El número.** El Higgs del plano 2, el que une Q₁ con u₃, tiene la masa al cuadrado más baja: −0,101 g² M_s². Su gemelo lleva color y da lo mismo. Son unos 1,5·10¹⁷ GeV, con 1 ÷ α = 32.

**Paso 5. Grupos de campos.** Un campo solo no puede crecer: hace falta un grupo con carga total cero.

| grupo | el más bajo hallado | no puede bajar de |
|---|---:|---:|
| solo neutros | −0,008 | −0,011 |
| Higgs y neutros, sin color | −0,035 | −0,038 |
| con Higgs y color | −0,038 | −0,067 |

**Paso 6. Veredicto.** *Los neutros no van primero.* Entre «solo Higgs» y «Higgs con color», la diferencia, 0,0025, es del tamaño del error. Aunque ganara el Higgs solo, su gemelo con solo color empata *exactamente*. Y si ganara, rompería la fuerza débil a la escala de la cuerda, 10¹⁷ GeV, no a 100 GeV.

**Qué decisión permite.** La 73 no sirve como base en el origen. Solo puede servir lejos de él, en un vacío donde ya haya un campo encendido que distinga el color de la débil. Ese campo tiene que romper la SU(3) grande sin que el lazo lo pida: es una elección que hay que contar.

## 1. La simetría (`symbolic`; equivalencia de V comprobada, `swap`)

- t⁷ genera el mismo grupo que t, porque 7 y 12 no tienen divisores comunes.
- Los planos (1, 7, 4)/12 pasan a (7, 49, 28)/12 = (7, 1, 4)/12: se cambian 1 y 2. El signo sigue puesto: 7 es impar.
- 7V equivale a V en los tres bloques, E8, E8 y E6. El giro de la red que lleva 7V a V manda la SU(3) de color a la SU(3) débil, y al revés. La SU(2) de ese bloque se queda.
- t⁵ hace lo mismo, con conjugación de carga. t¹¹ es solo la conjugación.
- Por tanto es un automorfismo de toda la cuerda. Vale a todos los órdenes en el origen.

Numéricamente: los 70 multipletes calculados se emparejan. El Higgs 174, −0,100802; su gemelo 2, −0,100797. T₃ es su propio gemelo.

*Las lecturas 73:0 y 73:1 de la lista son la misma física con los nombres cambiados.* `symbolic`

La 112 tiene la misma propiedad para t⁷: la SU(3) de color va a la débil, y la tercera SU(3) se queda. `symbolic`, comprobado por programa. Nunca he calculado sus masas exactas.

## 2. El programa y sus controles (`numerical`)

Suma sobre los 12 × 12 cajones, con la supercorriente de orden doce de build-onetest.

- Z(τ), Z(τ+1) y Z(−1/τ) iguales en todas las cifras impresas: 75,271006 − 1000,999174 i.
- Con solo las potencias pares de t sale la madre, con supercompañeras: Z = 0. Masas de 174, 2 y 119: 3·10⁻⁶ o menos.
- Un campo con traza anómala, 305, da en la madre −0,101325 = −48 ÷ 48π²: lo que toca a su carga, 64.
- Errores: red en z, corregida por 1/n² en los campos del cuadro de abajo; corte 2,3 o 2,8, hasta 0,001. La lista completa usa una red más gruesa, con un sesgo de hasta 0,002.

## 3. Masas (unidades de g² M_s²; `numerical`)

| campo | qué es | regla | exacto |
|---|---|---:|---:|
| 174 = H₂ | Higgs, une Q₁u₃ | −0,0802 | **−0,1012 ± 0,001** |
| 2 | su gemelo con color | −0,0802 | **−0,1012 ± 0,001** |
| 320 | el neutro más bajo | −0,0464 | **−0,0338 ± 0,001** |
| 119 = T₃ | triplete, une Q₁Q₂, u₁e₂, u₂e₁ | 0 | **−0,0016 ± 0,0005** |
| 199 = H₁ | Higgs, une Q₂u₃ | +0,0211 | +0,016 |
| 179 | triplete, une u₁e₃ y u₃e₁ | +0,0296 | +0,041 |
| 248, 264 | escalares impares | +0,0802 | +0,088 |

- **Error de la regla en orden doce:** 0,0085 de media cuadrática y 0,039 el peor, sobre los 676. En orden seis era 0,004 el peor de nueve. *La regla no sirve aquí para decidir diferencias de 0,01.*
- **T₃ sale ligeramente negativo.** Su masa no protege al protón en el origen.

## 4. ¿Triplete sobre Higgs por un número fijo? No

Unidades de 1 ÷ 48π², con los 64 escalares impares dentro. `numerical`, regla

| pareja | ordinaria | impares | total |
|---|---:|---:|---:|
| T₂′ − H₁ | 4 | 0 | 4 |
| T₁′ − H₂ | 20 | 32 | 52 |

Mi predicción de A3 era 8 y 40 para los impares, 12 y 60 para el total. **Ha fallado.** La idea de A2, «los impares cuentan dos veces lo de los pares», reproduce el 8 del orden seis y no vale en el doce. *El 8 sigue sin explicación.* En signo, el triplete queda por encima del Higgs en las dos parejas; en masas exactas también (+0,041 contra +0,016 y contra −0,101).

## 5. Grupos de carga cero con masas exactas

Cargas cero, sin dos miembros unidos por una fuerza ni por un producto de tres. «No puede bajar de» olvida la segunda condición. `numerical`

- Neutros: −0,0077 hallado, −0,0108 de cota.
- Sin color: −0,0351, búsqueda completa. Un cuarto del peso está en H₂.
- Cualquiera: −0,0376, búsqueda cortada; cota, −0,067. Casi un tercio en H₂; el resto, campos del cajón 6 con color y débil.

La cota de los neutros está muy por encima de −0,035: que van detrás es firme a un lazo. El orden entre los otros dos no lo es.

## 6. Límites

Un lazo, en el origen. Solo productos de tres en F = 0. Cada grupo se mira por su masa media: no he calculado hasta dónde crece ni cuánto tarda. No he mirado la rotura de la SU(3) débil ni la vida del vacío: son de otros encargos. Elegido de antemano: cuatro dimensiones, el giro y V. Frase de las 32 que rompe: la supersimetría en el espacio-tiempo.

## 7. Títulos propuestos

- **R18613** Cuerda 73: t → t⁷ es una simetría exacta que cambia el color por la SU(3) débil y el plano 1 por el 2. `symbolic`, equivalencia comprobada por programa
- **R18614** En su origen, todo grupo que rompe la débil tiene un gemelo de igual masa que rompe el color, a todos los órdenes. `symbolic`
- **R18615** Masas exactas a un lazo: H₂ y su gemelo −0,1012; neutro más bajo −0,0338; T₃ −0,0016. `numerical`
- **R18616** Error de la regla de recuento en orden doce: 0,0085 de media y 0,039 el peor. `numerical`
- **R18617** En la 73 los neutros no van primero: cota −0,011 contra −0,035 hallado. `numerical`
- **R18618** Entre Higgs solo y Higgs con color, 0,0025: sin decidir. `numerical`
- **R18619** La diferencia triplete − Higgs no es un número fijo en orden doce: 4 y 52. `numerical`, regla
- **R18630** La explicación «8 = 2 × 4» de los escalares impares es falsa en general. `numerical`
- **R18631** 73:0 y 73:1 son la misma física. `symbolic`

## 8. Siguiente paso exacto

Pedir a la lista de 115 las cuerdas con sitio en las que *ningún* t^m cambie el color por otra fuerza (orden `swap`, segundos por cuerda), y que el color quede fijado por la propia V. En la 73, calcular las masas en la dirección de build-weakthree que rompe la SU(3) débil: ahí la simetría ya no está.

## 9. Líneas para el mapa

- Cuerda 73, origen · descartado como vacío · color y débil son intercambiables; neutros detrás.
- Cuerda 73, lejos del origen · abierta · depende de un campo elegido que distinga color y débil.

## 10. Archivos

`scripts/build_exact73.py` (`rule`, `invariance`, `swap`, `exact`, `groups`), `data/build_exact73.txt`. Hacen falta `build_onetest12.py`, `build_onetest.py`, `build_whofirst.py` (rama build-nosusytop) y `build_twelve.py`, `build_oneturn.py` con su lista (rama build-excess).

## A. A mano, antes de calcular

**A1. La cuerda como madre más un signo.** La cuerda de t es la de t² (con supercompañeras) dividida otra vez por t, de orden dos sobre ella. La cuenta de un lazo tiene cuatro trozos:

- (1,1): la madre. Da cero a la masa, salvo la traza anómala;
- (1,t): los cajones pares, con el signo metido. Es lo que la regla llama parte ordinaria;
- (t,1) y (t,t): los cajones impares.

Los tres últimos son la misma función vista desde tres sitios: τ, −1/τ y 1 − 1/τ. Vale igual para h de orden seis, con h² de madre, y para t de orden doce.

**A2. De dónde sale el 8.** La regla mira solo los estados sin masa: el valor de esa función en los extremos. Si en una diferencia de masas los dos extremos dan el mismo valor c, los tres trozos suman

    c (pares) + 2c (impares) = 3c.

En las 75 cuerdas la parte ordinaria de m²(T) − m²(H) es 4. Entonces los impares deben dar 8, y el total 12. *Es lo que sale.* El 8 no es otro efecto: es el mismo 4 contado dos veces más. `heuristic`: que los dos extremos coincidan no lo he demostrado; solo lo que se sigue de ello.

**A3. Predicción para la 73.** La pareja que se puede comparar es la de un mismo cinco:

| cinco | triplete | Higgs | parte ordinaria de T − H |
|---|---|---|---:|
| B + D | T₂′ (u₁e₃, u₃e₁) | H₁ (Q₂u₃) | 6 − 2 = 4 |
| A + D | T₁′ (u₂e₃, u₃e₂) | H₂ (Q₁u₃) | 6 + 14 = 20 |

Si A2 vale, los impares darán 8 y 40, y los totales serán 12 y 60. Si no salen, A2 es una casualidad del orden seis. T₃ no tiene Higgs en su cinco (A + B): no hay predicción para él.

*Ya se ve que la diferencia no puede ser un número fijo en la 73:* la parte ordinaria es distinta en las dos parejas.

**A4. Comprobación prevista del programa.** La misma suma, solo con las potencias pares de t, es la madre: un escalar sin traza anómala debe dar masa cero.
