# build-onetest: ¿aguantan las cuerdas de una sola operación?

1. **Qué se ha construido.** La prueba de estabilidad de las cuerdas con una sola operación: las 147 distintas de orden seis, y las dos mejores de orden doce, 73 y 112.
2. **Qué cambia.** *Ninguna queda como base.* Las 149 tienen direcciones en las que la energía baja sin freno a nivel clásico, y lo que cae lleva carga eléctrica. En 73 se enciende antes un grupo con Higgs o color que los neutros; en 112, uno con carga eléctrica.
3. **Nuevo:** ese resultado; que repartir las familias entre cajones no salva; que las 147 tienen la misma energía de vacío, +0,0132 M_s⁴. **Comprobación:** la regla de signos contra nueve masas exactas, y el choque K de orden doce calculado desde los dos lados.

> **Nota del mismo día, de build-lifetime.** «Cae» quiere decir aquí que hay una región más baja a cuarto orden, no que el vacío dure poco. En 73 la vida está sin decidir: no hay túnel rápido con campos menores que M_s. Sigue apartada por lo que enciende primero. Las masas² de 73 y 112 están en g² M_s². Los números de parejas son cotas por exceso; las direcciones planas que caen no cambian.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18476 a R18479 y R18520 a R18529, solo propuestas. Un autor, sin lector. Datos: `data/build_onetest.txt`. Código: `scripts/build_onetest.py` (orden seis) y `scripts/build_onetest12.py` (orden doce). *La parte A, al final, se escribió y subió antes de contar.*

## Para el propietario, por pasos

**Paso 1. La idea de la cuerda.** Una sola operación h hace dos trabajos: pliega el espacio oculto y quita las supercompañeras. Repetirla da cajones: h una vez, dos veces, tres veces…

- *Cajones pares:* ahí están los quarks y los leptones.
- *Cajones impares:* ahí nacen escalares nuevos, sueltos, sin supercompañera.

**Paso 2. Por qué preocupan los sueltos.** La supersimetría de los pares obliga a que su energía sea una suma de cuadrados, que nunca baja de cero. Los sueltos no tienen esa protección. Si un campo neutro φ se enciende, la masa² de un suelto χ cambia en K · φ². Si K es negativo, χ se vuelve inestable.

**Paso 3. La prueba.** Tomo combinaciones de neutros que no cuestan energía por sí solas. Sumo los K de cada suelto con esos neutros.

- Suma positiva: el suelto aguanta.
- Suma negativa: cuanto más se enciende φ, más baja la energía, y el freno propio de χ no basta. *La cuerda cae.*

**Paso 4. El resultado en orden seis.** Caen las 147. También las 99 que reparten las familias entre dos cajones. Casi todos los sueltos tienen una caída: 2490 de 2522.

**Paso 5. Lo que cae rompe la electricidad.** La ley de cargas dice carga + color/3 = medio entero en los cajones impares. *Un suelto nunca es neutro.* No hay caída inocente.

**Paso 6. La cuerda 73, de orden doce.** Trae los tres planos distintos y muy pocos sueltos: 64, el mínimo de las 115 de su clase. No sienten ni el color ni la fuerza débil, pero sí la carga eléctrica. Y caen: K llega a −1,375, y el límite es −0,707. Los empujan seis neutros del cajón 4.

*Algo mejora:* sus sueltos empiezan con masa² alta, +0,080 g² M_s². Siguiendo a los neutros que ella enciende, aguantan hasta φ² = 0,21 M_s² o más. En varias de orden seis caían ya en 0,03.

**Paso 7. ¿Qué se enciende primero?** Masa² media del grupo más negativo, por la regla de signos:

| cuerda | neutros | el grupo más bajo | qué rompe |
|---|---:|---:|---|
| 11 | −0,032 | −0,032, neutros | nada, pero arrastra a los sueltos |
| 32 | −0,038 | −0,038, neutros | nada al principio; el color va muy cerca |
| 12 | −0,015 | −0,025, con color y Higgs | color |
| 31 | −0,013 | −0,054, Higgs con neutros | fuerza débil |
| **73** | no bajan de −0,011 | **−0,031 o menos, con color y Higgs** | débil y color |
| **112** | cero | **−0,034, eléctricos** | electricidad |

**Paso 8. La energía de vacío.** Las 147 tienen el mismo número, +0,0132 M_s⁴. *La energía de vacío no sirve para elegir entre ellas.*

**Paso 9. La decisión.** No tomar 73 ni 112 como base tal como están. De 73 sirve el reparto de los planos. A la cuerda siguiente hay que pedirle algo sobre los cajones impares desde el principio.

## 1. La lista y las pruebas, orden seis (`numerical`)

| prueba | quedan, de 147 |
|---|---:|
| distintas por su espectro (450 limpias en total) | 147 |
| con candado para las cargas fraccionarias | 110 |
| y sin fuerza de la derecha: solo SU(3) × SU(2) | 18 |
| o con fuerza de la derecha y freno de masa² negativa | 0 de 92 |
| sin pareja que caiga | 0 |
| sin dirección plana que caiga | 0 |

- **Los frenos.** En las 92 con fuerza de la derecha, todos tienen masa² positiva: el menor, +0,0042. Ninguno tiene el producto freno · freno · sextete.
- **Familias en un cajón o repartidas.** 48 las tienen todas en el cajón 4: caen 48. 99 las reparten entre los cajones 0 y 4: caen 99. En las de dos operaciones el reparto sí separaba a las que aguantan; aquí no.
- **Sueltos que tienen caída**, por cajón: 1 con color 258, solo eléctricos 646, con débil 830; 3 con color 148, eléctricos 358, con débil 250. Los 32 que se libran son del cajón 1 y tienen color.
- Todas tienen sueltos en los cajones 1 y 3.

## 2. El criterio, por partes

- K es el término χ² φ² de la amplitud de cuatro escalares a nivel árbol. Usa los operadores de los estados, no un lagrangiano supuesto.
- Una pareja cae si K < −√(2q), con q el freno propio de χ.
- Una dirección plana cae si Σ K u < 0, con D = 0 y sin dos campos en un producto de tres.
- *Es exacto a cuarto orden y campo pequeño.* No dice dónde termina la caída. `symbolic`, con la lista `numerical`

**La regla de signos contra masas exactas**, cuerda 11: nueve masas, error máximo 0,004. Dos de ellas son sueltas: −0,0337 contra −0,0359, y +0,0138 contra +0,0148.

## 3. La cuerda 73 y la 112, orden doce (`numerical`)

He rehecho la corriente de supersimetría para el giro (1, 7, 4)/12. En el marco donde el giro es un desplazamiento, cada plano usa raíces de altura 1, 7 o 4, y sus opuestas.

| | 73 | 112 |
|---|---|---|
| fermiones, escalares reales | 464, 676 | 444, 660 |
| sueltos reales; cajones | 64; 3 y 9 | 64; 3 y 9 |
| sienten | carga eléctrica, SU(8), una SU(2) oculta | igual, con la SU(2) de nuestro bloque |
| masa² de los sueltos | +0,080 | +0,042 |
| neutros ordinarios | 119 | 115 |
| límite de K | −0,707 | −0,707 |
| K mínimo de cada múltiplo | −1,375 y −1,375 | −1,375 y −0,375 |
| parejas que caen | 12 | 6 |
| Σ K u mínimo en planas | −0,429 y −0,125 | −0,444 y −0,222 |

- **Quién empuja.** En 73, todo K por debajo del límite viene de seis neutros del cajón 4 para cada suelto. En 112, de tres del cajón 4 y tres del plano 2. Los demás K están entre −0,375 y +0,375, y la media es casi cero en 73 y algo positiva en 112.
- **Por su propio camino.** En 73, los neutros que ella enciende dan Σ K u entre −0,06 y −0,38. Un suelto se vuelve negativo con φ² = 0,21 si son multipletes neutros, y 0,43 si se admiten componentes neutras. En 112 los neutros no se encienden a este orden.
- **Quién va primero en 73.** He hallado un grupo con −0,0311. Lleva Higgs, color y neutros. La cota para los neutros solos es −0,0113, y para todo lo que no tiene color, −0,0302. *Los neutros quedan detrás con margen.* Entre Higgs solo y Higgs con color, la diferencia es menor que el error de la regla: no está decidido.
- **Quién va primero en 112.** Una pareja de campos eléctricos del cajón 6, con −0,0338. La cota para los neutros es 0. Rompe la electricidad.
- **Las 115.** Ninguna está libre de sueltos. El mínimo es 64, y lo tienen 52 cuerdas.

**Controles.** Contenido igual al de build-threeplanes. K de dos campos ordinarios contra sus cargas: 3 · 10⁻⁶. K de suelto con ordinario, calculado con la corriente en uno u otro: iguales.

## 4. Energía de vacío y fuerzas, orden seis

- Las 147 dan la misma función de un lazo en un punto de prueba, 4326,9245 − 3362,2543 i, y bosones − fermiones = 48. V = +0,01322 M_s⁴, integrada en cinco cuerdas. *Por qué coinciden no está demostrado.* `numerical`
- **Fuerzas**, un lazo, k_Y = 5/3, masas de parejas libres. Fallo en 1 ÷ α: 31 y 32, 0,0, con parejas de carga un medio ligeras; 11 y 38, 2,9; 12, 6,1. Contra 10:19, 0,0. Son masas elegidas: dice «cabe».
- **El top.** En las 75 de solo SU(3) × SU(2), un Higgs da masa a dos quarks iguales. El top no sale solo.

## 5. Lo que queda y por qué caen

- Los que caen nacen en los cajones 1 y 3 en orden seis, y 3 y 9 en orden doce.
- *Cambiar k no basta.* Con k = 2, solo el cajón 3 podría dar sueltos neutros; los del 1 llevarían tercios. Y k = 1 y k = 2 ya no daban familias. `symbolic`
- Contra las 48 de dos operaciones: allí aguantan 9, las que reparten las familias 2 + 1. *Hoy, dos operaciones aguantan mejor que una.*

**Elegido:** cuatro dimensiones, seis coordenadas compactas, la red izquierda, el giro, V y el sitio de nuestras fuerzas. **Reproducido:** tres familias, sus cargas y k_Y = 5/3.

## 6. Límites

- Árbol a cuarto orden para la caída; un lazo en el origen para quién va primero. No he calculado términos de sexto orden, que podrían frenar la caída más lejos.
- En 73 y 112 las masas son solo de la regla de signos: error medido de 0,004 en orden seis, no medido en orden doce.
- Varias búsquedas de direcciones se cortaron: dan una dirección que existe, no la mejor. Las cotas del apartado 3 sí son completas.
- De las 115 de orden doce solo he probado dos, y un sitio de cada una. La segunda red de orden doce sigue abierta.
- No he mirado D = F = 0 de 73 ni qué rompe su SU(3) débil: lo hace otro encargo.

## 7. Títulos propuestos

- **R18476** En una cuerda de un generador con signo y k impar, todo escalar de cajón impar lleva carga fraccionaria. `symbolic`
- **R18477** Las 147 cuerdas distintas de orden seis tienen una dirección D = F = 0 que cae a cuarto orden. `numerical`
- **R18478** En esa clase, repartir las familias entre cajones no evita la caída. `numerical`
- **R18479** Ninguna de las 92 con fuerza de la derecha tiene un freno de masa² negativa. `numerical`, regla de signos
- **R18520** Las 147 tienen la misma función de un lazo en un punto de prueba; V = +0,0132 M_s⁴ en las cinco integradas. `numerical`
- **R18521** La regla de signos vale con un generador: nueve masas, error de 0,004. `numerical`
- **R18522** La cuerda 73 cae: K = −1,375 contra un límite de −0,707. `numerical`
- **R18523** La cuerda 112 cae igual, y antes enciende campos eléctricos. `numerical`, regla de signos
- **R18524** En 73, un grupo con Higgs y color va por delante de los neutros. `numerical`, regla de signos
- **R18525** Las 115 de orden doce tienen al menos 64 escalares impares. `numerical`, lista cerrada

R18526 a R18529 quedan libres.

## 8. Siguiente paso exacto

Mirar por qué K = −1,375 aparece solo con unos pocos neutros. Es una cuenta a mano: qué estado intermedio, del cajón 3 + 4 = 7 o 4 − 3 = 1, da ese valor. Después, convertirlo en una condición sobre V y filtrar con ella las otras 113 *antes* de mirar familias o masas. Decide si alguna cuerda de una operación puede aguantar.

## 9. Líneas para el mapa

- Cuerdas de un generador de orden seis, 147 · apartadas como base · todas tienen caída; las miradas, además, por sueltos negativos, color o Higgs
- Cuerda 73 · apartada como base · enciende antes Higgs o color; hay caída por los cajones 3 y 9, con vida sin decidir
- Cuerda 112 · apartada como base · enciende antes campos eléctricos; también hay caída, con vida sin mirar
- Las otras 113 de orden doce · abiertas · falta la condición a mano

## A. A mano: qué cambia en mis pruebas con un solo generador h

**A1. Qué escalares se heredan.** Los cajones pares, a = 0, 2, 4, son los de la cuerda de h², que tiene supercompañeras, recortados por h³. Entre ellos el potencial clásico sigue siendo D² + F²: un recorte no cambia las amplitudes de los que quedan. Los neutros con D = F = 0 siguen planos a ese nivel. `symbolic`

**A2. Cuáles nacen sueltos.** Los cajones impares, a = 1, 3, 5, llevan el signo. Sus escalares no tienen supercompañera en ninguna cuerda madre. No entran en W. Su choque con los neutros, K, sale de la amplitud de cuatro escalares, y puede ser negativo.

**A3. ¿Valen el criterio K y la regla de signos?** Sí, sin cambiar nada. Usan solo los operadores de los estados: vector izquierdo, vector derecho y corriente de supersimetría. Son los mismos en las dos clases. Cambia la lista de estados: antes había cajones con signo y vuelta independientes; ahora el signo es la paridad del cajón. `symbolic`

**A4. Lo que la ley de cargas dice de la caída.** La ley de build-oneturn es Q + color/3 = a · k/6 (mod 1). Con k = 3 y a impar da un medio. *Un escalar impar nunca es neutro:* siempre lleva carga eléctrica fraccionaria, sola o con color o fuerza débil. Por tanto:

- con k = 3, si un escalar impar cae, se rompe la electricidad. No hay caída inocente;
- con k = 1 pasa lo mismo: los cajones 1, 3 y 5 llevan 1/6, 1/2 y 5/6;
- con k = 2 el cajón 3 lleva carga entera. *Solo ahí* un escalar impar puede ser neutro y caer sin daño. Los cajones 1 y 5 llevan tercios.

`symbolic`. En las cuerdas de dos operaciones esto no ocurría: 10:19 y 9:20 tienen escalares de la división neutros.
