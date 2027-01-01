**Qué se ha construido:** una cuerda de cuatro dimensiones sin supercompañeras a ninguna energía y sin taquión. Tiene tres familias, la media carga atada en un SU(8) oculto, un solo quark pesado y las tres fuerzas juntas en la cuerda con un fallo de 0,12. Etiqueta **D20, con las condiciones del paso 7**.
**Qué predicción cambia:** no hay supercompañeras que buscar. M_R sale, no se pone: 4 · 10¹¹ a 1,3 · 10¹² GeV. Los neutrinos derechos pesan de 3 · 10¹¹ a 1,5 · 10¹² GeV. Los campos de color de más pesan 10⁴ GeV o más, según el tamaño x.
**Qué es nuevo y qué es comprobación:** nuevo, que *un solo paso de orden dos hace cuatro trabajos* (separa las fuerzas, deja 6 ÷ 2 = 3 familias, ata la media carga y quita las supercompañeras), y el punto con todos los filtros a la vez. Comprobación: anomalías cero y el mismo contenido que la cuerda con supercompañeras cuando se quita el signo.

> **Corregido el 1 de enero de 2027 (integración 117).** El fallo de 0,12 del punto de 48 campos no vale: dejaba que un conjugado diera masa a nivel árbol. Con la regla buena sale de 0,7 a 0,8 (R18239, R18276). D20 sigue abierta en otro punto, 42 campos, con 0,21 y 0,10. Las cifras de 9:0 (0,12) y 11:0 (0,78) llevan la misma regla antigua; 9:0 está rehecha en `build-loop20.md` y 11:0 no. Falta además un fermión 70 de SU(8), que pesa solo (`build-end8.md`).

# build-nolock: sin supercompañeras y con la media carga atada

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18230 a R18249, solo propuestas. Un autor, sin lector, nivel árbol y un lazo. La sección A se escribió y se subió antes de hacer ninguna lista (486de377) y no se ha tocado.

## Para el propietario

**Paso 1. La idea.** Partimos de una cuerda con seis familias y supercompañeras. Le aplicamos una operación que, hecha dos veces, no hace nada. Solo sobrevive lo que queda igual al aplicarla. *Por eso es una operación de orden dos.*

**Paso 2. Qué hace esa operación.** Combina dos cosas. Una es el paso W, que ya conocíamos. La otra es cambiar el signo a los fermiones. Con las dos juntas:

- la fuerza unida se separa en color, fuerza débil izquierda y fuerza derecha;
- las familias pasan de 6 a 6 ÷ 2 = 3;
- la fuerza oculta E7 se reduce a SU(8), que ata las partículas de carga eléctrica 1/2: nunca salen sueltas;
- de cada pareja partícula y supercompañera solo queda una de las dos.

*Antes hacían falta dos ingredientes separados para esto. Ahora basta uno.* La cuenta del candado es exacta. El contenido lo ha comprobado el ordenador.

**Paso 3. El peligro.** Sin supercompañeras casi siempre aparece un taquión, una partícula que indica que el vacío se deshace. He mirado la lista completa:

| Filtro | Quedan |
|---|---:|
| cuerdas divididas | 70 648 |
| sin taquión | 8 844 |
| con tres familias exactas | 524 |
| y de verdad sin supercompañeras | 444 |
| y con el candado entero | 164 |

**Paso 4. Los ochos.** SU(8) se vuelve fuerte a unos 10¹⁴ GeV y junta sus partículas en parejas. Si algunas sienten la fuerza débil, esas parejas la rompen a 10¹⁴ GeV y no a 246 GeV. De las doce que calculé con la fuerza unida entera, *quedan cuatro*: en ellas los ochos no sienten la fuerza débil. Este paso es un argumento físico, no una demostración.

**Paso 5. Encender campos.** Tal como sale, la mejor cuerda falla en las fuerzas por más de 4 unidades. Hay que decidir qué campos neutros toman valor. He mirado todas las reglas de orden tres para elegirlos:

| Filtro, en este orden | Quedan |
|---|---:|
| reglas | 29 525 |
| un quark pesado que sea de nuestras familias | 17 861 |
| con las fuerzas de más en equilibrio | 17 198 |
| con el campo que rompe la fuerza derecha y su espejo | 14 058 |
| y con solo nuestras fuerzas y SU(8) | 7 483 |

**Paso 6. Las fuerzas.** De esos 7 483 he calculado los más completos de cada tipo. En el mejor, las tres fuerzas valen en la cuerda

    1/α = 33,8   33,9   33,7

El fallo es 0,12; mi margen era 1. El tamaño x de los campos es libre, pero *no hace falta afinarlo*: entre 0,17 y 1 el fallo va de 0,05 a 0,17. Antes de la lista había escrito a mano qué contenido haría falta: seis fermiones de color de más, con un fallo de 0,1. Es el que ha salido, con una pareja más.

**Paso 7. Qué falta para que sea nuestro universo.**

1. *Cómo acaba SU(8).* Hay dos finales posibles. En uno quedan partículas cargadas casi sin masa, y la cuerda muere. En el otro no queda nada. La física de fuerzas fuertes no lo ha decidido.
2. *La energía del vacío y el tamaño del acoplamiento* (el dilatón). No los he resuelto. Sin supercompañeras son el problema más serio.
3. *La masa de los escalares.* A un lazo puede salir con el signo malo. No está calculada, y el Higgs ligero se elige a mano.
4. *Los neutrinos ligeros* salen a 0,001 eV como mucho. El dato es 0,05 eV: se quedan cortos por unas 60 veces con un solo Higgs.

**Elegido y reproducido.** Elegidos: el giro, el paso, la operación, la regla de orden tres, el tamaño x y qué Higgs es el ligero. Reproducidos: tres familias, un solo quark pesado y una igualdad entre las fuerzas (las otras dos fijan M_R y la fuerza común). *Es una candidata, no una predicción confirmada: viene de una lista larga.* Una cuerda hermana, 9:0, da el mismo fallo de 0,12.

## 1. La cuerda

`numerical`, salvo lo indicado. Órdenes en `build_nolock.py`; salidas en `data/build_nolock.txt`.

- E8 × E8 × E6 a la izquierda, giro derecho (1,1,2)/6, V = (10, 21, 37) de orden seis, línea (108, 233, 100, 1), paso W de orden dos. División s = (−1)^F con d = 0 y signos (0, 1). El signo relativo con W equivale a usar W · (−1)^F (`symbolic`, sección A2).
- Fuerzas: SU(4) × SU(2) × SU(2) × SU(8), tres SU(2) más y U(1). Las tres SU(2) y las U(1) se rompen en el punto.
- Sin masa a nivel árbol: 444 fermiones, 764 escalares, 78 vectores (sin contar los de Cartan). Taquiones: 0. Gravitinos: 0.
- Anomalía cúbica cero salvo la parte de un solo axión, con c = 1/12 en 12 cuerdas revisadas. Sin s salen los 412 campos quirales y 84 gauginos de la cuerda con supercompañeras.
- Los 94 contenidos se reducen a 20 distintos. Las clases d se cuentan iguales si tienen las mismas fases en las raíces.
- **Un aviso para otras divisiones sin supercompañeras:** 80 de las 524 las recuperan en los sectores nuevos. Hay que contar gravitinos, no basta con mirar el sector sin girar.

## 2. Primera muerte de cada hermana

| Cuerda | Estado | Razón |
|---|---|---|
| 10:0 | **viva, D20 condicionada** | fallo 0,12 |
| 9:0, V = (10, 21, 37) | viva, D20 condicionada | fallo 0,12 con 46 campos grandes, M_R = 10¹²; de 24 puntos, 4 por debajo de 1 |
| 11:0, V = (10, 21, 37) | viva, más justa | fallo 0,78; de 24 puntos, 4 por debajo de 1 |
| 8:0, V = (10, 15, 52) | muerta en esta lista | fuerzas: fallo mínimo 2,99 en los 10 tipos que podían cerrar |
| 14:0, 15:0, 14:1, 15:1 | muertas | ochos (2_L; 8̄): SU(8) rompe la fuerza débil (`heuristic`) |
| contenidos 12, 13 y otros con SU(6) | sin calcular | el candado vale, pero no hay SU(4) × SU(2) × SU(2) entera |
| (8, 5, 4) con giro (1,2,3)/6 | sin calcular | pide otra red izquierda, E8 × E8 × D4 × A2, que este programa no tiene |

## 3. El punto

48 escalares grandes y 5 que rompen SU(4) × SU(2)_R (cuatro de un signo y uno espejo). D = 0 se cumple con todos los valores al cuadrado entre 0,18 y 1. No queda ninguna U(1) aparte de la hipercarga; las raíces que quedan son 8 nuestras y 56 de SU(8).

Una masa hecha con n campos grandes y b que rompen vale M · xⁿ · (M_R/M)ᵇ. Las parejas de más, en GeV, con x = 0,6 y M_R = 10¹²:

| Parejas | Masas |
|---|---|
| tipo d, 9 | 7 · 10⁵; 2 · 10⁶; cinco entre 4 · 10¹¹ y 10¹²; 6 · 10¹⁶; 3 · 10¹⁷ |
| tipo L, 8 | tres a 4 · 10¹¹; cinco de 6 · 10¹⁶ a 3 · 10¹⁷ |
| tipo Q, 2 | 6 · 10⁶; 2 · 10¹⁷ |
| tipo u, 2, y tipo e, 2 | 7 · 10⁵; 3 · 10¹⁷ |

Las masas son los valores propios de matrices con números del orden de 1, no conocidos. El valor es bueno en un factor de unas pocas veces. La mínima baja a 9 · 10³ GeV con x = 0,17.

**Robustez** (`build_nolock_robust.py`, M = 5 · 10¹⁷ GeV fija):

| Cambio | Fallo | M_R en GeV |
|---|---:|---:|
| x = 0,17 / 0,3 / 0,6 / 1 | 0,17 / 0,14 / 0,12 / 0,05 | 4 · 10¹¹ / 6 · 10¹¹ / 10¹² / 1,3 · 10¹² |
| los ochos pesan en la cuerda | 0,05 | 2 · 10¹³ |
| los ochos ligeros hasta M_R | 0,18 | 5 · 10¹⁰ |
| b de SU(8) 20 / 29 | 0,10 / 0,06 | 4 · 10¹¹ / 1,3 · 10¹² |

El fallo aguanta en todos. *M_R no: depende de los ochos, y va de 5 · 10¹⁰ a 2 · 10¹³ GeV.*

**Top.** Hay siete choques Q u H de primer orden, con siete Higgs distintos. Con números al azar de orden 1 en las masas, sobre las familias ligeras quedan dos: de 0,4 a 0,8 veces la fuerza de la cuerda. En cada uno pesa un solo quark; los otros dos dan 0 a primer orden. *Las masas de bottom, tau y las familias ligeras no están calculadas.*

**Neutrinos.** Hay 131 fermiones neutros; todos reciben masa. Los seis estados que son sobre todo neutrinos derechos pesan de 3 · 10¹¹ a 1,5 · 10¹² GeV, emparejados con neutros ocultos. Por eso los ligeros salen tan ligeros: 8 · 10⁻⁴ eV el mayor, 6 · 10⁻⁵ el segundo. Un Higgs que mezcle varios de los 21 escalares puede cambiarlo; no lo he hecho.

**Protón** (`heuristic`). Los vectores de SU(4) no lo rompen. Los de la fuerza unida pesan como la cuerda: con M = 5 · 10¹⁷, unos 10⁴² años, fuera de alcance. Lo que puede romperlo son los escalares de color (6,1,1), compañeros de los Higgs. Si pesan cerca de la cuerda, no molestan. Su masa a un lazo no está calculada.

## 4. Lo que casi me engaña

- El primer punto que cerraba (fallo 0,88, y 0,11 con las masas exactas) **perdía el top**: el quark del choque de primer orden era justo el que se hacía pesado. Por eso el top va ahora primero en la lista.
- Mi estimación de cuerdas sin taquión, "unas pocas por ciento o menos", era baja: son el 12,5 %.
- Contaba los ochos como ligeros hasta M_R. SU(8) se hace fuerte antes, a unos 1,4 · 10¹⁴ GeV si 1/α = 33,8. Corregido; el fallo del punto cambia de 0,18 a 0,12.
- Repartía las masas de las parejas con una sola cuenta global. Ahora uso los valores propios.

## 5. Límites

- *Fuerzas:* un lazo, sin umbrales de la cuerda. Los 764 escalares, salvo un Higgs y un (4,1,2), se suponen pesados en la cuerda. Si pesan 50 veces menos, el fallo puede cambiar en algunas décimas o más: es lo primero que hay que calcular.
- *Lista de reglas:* completa en orden tres para el lugar 0 de 10:0, 9:0, 11:0 y 8:0 (en 8:0 el programa de D = 0 falló en una regla, no contada). En las hermanas solo hay un punto por tipo, x = 0,6, y en 9:0 y 11:0 solo 24 de 54 tipos. En 10:0, las fuerzas exactas solo en los dos conjuntos mayores de cada uno de los 41 tipos que podían cerrar: 82 puntos, de los que 5 tipos quedan por debajo de 1. Las masas miran hasta 4 campos grandes y 2 que rompen.
- *La regla elige qué campos se encienden.* No he demostrado que el potencial los encienda.
- *SU(8):* los dos finales los conozco por resúmenes de búsqueda; no he abierto los artículos.
- *Frase de la lista de 32 que rompe:* la supersimetría del espacio y el tiempo.
- *Proceso:* dos veces lancé durante unos minutos un segundo proceso junto al de la lista. No afecta a los números.

## 6. Títulos propuestos para el registro

- **R18230** (`symbolic`): con giro de orden seis y paso de orden dos, W · (−1)^F separa las fuerzas, parte las familias y conserva el candado de SU(8).
- **R18231** (`numerical`): lista completa de orden dos: 70 648, 8 844 sin taquión, 444 con tres familias y sin gravitino, 164 con candado.
- **R18232** (`numerical`): 80 de 524 divisiones por (−1)^F recuperan las supercompañeras en los sectores nuevos.
- **R18233** (`numerical`): punto D20 de (10, 21, 37), condicionado: fallo 0,12, un top, solo nuestras fuerzas y SU(8).
- **R18234** (`heuristic`): los ochos (2_L; 8̄) no valen, porque SU(8) rompe la fuerza débil a unos 10¹⁴ GeV.

**Líneas para el mapa.** D20 · viva con condiciones · sin supercompañeras ni taquión, 3 familias, un top, fuerzas a 0,12; falta cómo acaba SU(8) y la energía del vacío. 14:0 y 15:0 · muertas · los ochos rompen la fuerza débil.

## 7. Siguiente paso exacto

Calcular a un lazo la energía del vacío de esta cuerda y el signo de la masa de sus escalares, primero los (6,1,1) y los 48 encendidos. *Si alguno de color sale con signo malo, D20 muere.* Después, el final de SU(8).

## A. A mano, antes de la lista

### A1. La división

La operación es s = (−1)^F · exp(2πi d·p), con 2d en la red izquierda. (−1)^F es el signo de los fermiones. De cada campo de la cuerda con supercompañeras queda el fermión si su fase d·p es 1/2 y el escalar si es 0.

- Q y u quedan como fermiones si los dos son impares. Entonces H es par en Q u H: *queda como escalar*.
- El quark derecho y el izquierdo de una familia de SU(4) × SU(2) × SU(2) son un 16 de SO(10); H y el (6) están en un 10. En la parte visible d puede ser el giro completo de SO(10): 16 impar, 10 par. O ese giro combinado con el paso W, y entonces de cada 10 queda el (6) como fermión y H como escalar.
- **Orden tres:** no puede. (−1)^F tiene orden dos. Una operación de orden seis que la contenga es s por otra de orden tres que respeta las supercompañeras, o sea, otra línea más. *Solo hago orden dos.* `symbolic`

### A2. ¿Aguanta el candado?

Con el paso nuevo un estado tiene p = l + aV + bW + cd. Sea x la raíz visible que une color y fuerza débil, e y una raíz oculta de la clase 4 de SU(8). La cuenta de build-noexo pide

    V·(x + y),  W·(x + y),  d·(x + y)  enteros los tres.

Entonces p·x + p·y es entero en todos los sectores nuevos, a cualquier masa. Las 70 raíces y tienen la misma fase con d si d deja entera SU(8). Quedan dos casos:

1. d·x entero y d·y entero: vale el candado.
2. d·x y d·y semienteros: vale también. Es el caso 1 con s·W en lugar de s.
3. Uno entero y el otro no: *el candado se rompe* en los sectores de s, aunque se cumpla en los de antes.

Si d corta SU(8), basta que una sola y tenga la fase buena, pero ata una fuerza más pequeña. `symbolic`

### A3. El taquión

Solo puede aparecer en una clase del lado derecho, en los sectores de s. Energías (`symbolic`, orden `doors`, la misma cuenta de build-notachyon):

| Sector del giro | (1,1,2)/6 | (1,2,3)/6 |
|---|---|---|
| sin girar | p² = 1 | p² = 1 |
| θ | **p² = 5/3** | cerrado |
| θ² | cerrado | **p² = 5/3** |
| θ³ | cerrado (justo sin masa) | cerrado (justo sin masa) |

Con el paso W cada puerta es doble: hay que mirar d y d + W.

*Profundidad.* La puerta se cierra si V + d está a más de 5/3 de todo punto de la red, y V + W + d también. Lo más hondo de E8 es 1 y de E6*, 2/3. En estas cuerdas la segunda E8 deja SU(8), y en una de las dos puertas deja E7: ahí solo aporta 1/2 como mucho. Quedan 1 + 1/2 + 2/3 = 2,17 como techo, y hacen falta 5/3. *Cabe, con poca holgura.*

*Número.* En E8 × E8 × E6* un desplazamiento típico tiene (2π)¹¹ · √3 ÷ 10! · (5/6)¹⁰ ÷ 6 ≈ 8 vectores de norma 5/3. Son dos puertas, luego unos 15. Sin una razón, la probabilidad de ninguno es e⁻¹⁵. *Espero que casi todas las divisiones tengan taquión y que pasen solo las hondas, unas pocas por ciento o menos.* En (1,2,3)/6 la puerta está en θ², que además proyecta: espero menos vectores y más supervivientes. `heuristic`

### A4. Las fuerzas

Un lazo, sin supercompañeras. Hasta M_R, lo conocido. Encima, SU(4) × SU(2) × SU(2) con tres familias, un Higgs (1,2,2) y un campo (4,1,2) que rompe, los dos escalares. Se pide que las tres 1/α coincidan a 5 · 10¹⁷ GeV; M_R sale. Fallo = mitad de la separación (orden `forces`):

| Contenido de más, ligero por encima de M_R | Fallo | M_R en GeV |
|---|---:|---:|
| nada | 3,2 | 3 · 10¹³ |
| los dos (2_R, 8) | 4,8 | 9 · 10¹⁰ |
| 4 fermiones (6,1,1) | 1,1 | 3 · 10¹³ |
| **6 fermiones (6,1,1)** | **0,1** | 3 · 10¹³ |
| 8 fermiones (6,1,1) | 0,8 | 7 · 10¹³ |
| 6 fermiones (6,1,1) y los (2_R, 8) | 0,1 | 10¹¹ |
| 4 fermiones (6,1,1) y una pareja (4,1,2) | 0,02 | 3 · 10¹² |

Con lo mínimo esta cadena se junta a 3 · 10¹⁵ GeV: *170 veces por debajo de la cuerda*. **Número escrito antes de la lista: hacen falta de 5 a 8 fermiones (6,1,1), o cuatro con una pareja (4,1,2).** Los (2_R, 8) no cambian ese número, solo bajan M_R a 10¹¹ GeV. El caso 2 de A2 es el que da fermiones (6,1,1) y Higgs escalares a la vez. `heuristic`: supone masas en M_R exacta y una 1/α de unos 47, muy débil para la cuerda.

### A5. SU(8) sin supercompañeras

- *El tamaño.* Con fermiones 28 y cuatro 8̄, b = 88/3 − 10/3 = 26. Con 1/α = 47 en la cuerda, Λ = 5 · 10¹⁷ · e^(−2π·47/26) ≈ 6 · 10¹² GeV.
- *Cómo acaba.* No está decidido en la literatura. No he abierto los artículos; solo he visto resúmenes de una búsqueda. Hay dos finales propuestos.
  1. *Sin romper la simetría entre los 8̄.* Quedan compuestos sin masa de tipo 8̄ · 28 · 8̄, simétricos en los dos 8̄. Con cuatro son diez.
  2. *Rompiéndola a Sp(4)*, como en build-eight. Para N par solo quedan escalares.
- *La carga.* En el candado cada ocho lleva carga +1/2 o −1/2. Un compuesto con dos ochos iguales lleva ±1. En el final 1 hay al menos cuatro así. Su masa necesita un choque de seis fermiones, m ≈ Λ⁶ ÷ M⁵, *muy por debajo de 1 GeV*. **Una partícula cargada así no existe: el final 1 mata la cuerda.** El final 2 no.
- *Regla de diseño:* mejor una cuerda en la que la división deje SU(8) sin 28 neto. Entonces los ochos se emparejan 8 · 8̄ y no queda nada. `heuristic`

### A6. Qué la mata, dicho antes

En este orden; en la primera, paro:

1. Taquión en todas las divisiones que dejan Q y u como fermiones.
2. Ninguna sin taquión con tres familias exactas.
3. Candado roto (caso 3 de A2).
4. Ningún top a primer orden, o dos iguales con el mismo Higgs.
5. Ningún escalar (4,1,2) con su espejo.
6. Fuerzas: más de 1 con las masas de la propia cuerda.

*Abierto y no resuelto aquí:* la energía del vacío, el dilatón y la masa del Higgs a un lazo.
