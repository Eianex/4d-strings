# build-m1su3: M1 con su SU(3) oculta entera

> **Corrección del 31 de diciembre de 2026 (build-m1world).** La lectura «con los ceros» de la sección D estaba mal: un campo apagado contaba con un valor mínimo. Lo correcto es 17.8, 19.3, 16.8 y 16.5 en el punto de 27 campos, y 18.0, 19.8, 16.2 y 16.9 en el de 25. Además, **los doce puntos mueren**: el bottom no comparte doblete con el top.

- **Construido:** doce puntos de M1 con D = F = 0 hasta choques de cuatro campos (coeficientes exactos), que dejan solo nuestras fuerzas y la SU(3) oculta, con paridad de materia y con masa para toda la materia oculta.
- **Qué cambia:** M1 vuelve a ser cuerda de trabajo. El primer fallo es el encuentro de las fuerzas con el freno, y es *del punto*: falta conocer unos coeficientes, no falta nada en la cuerda.
- **Nuevo y comprobación:** nuevos, las 9 paridades que dan masa a la materia oculta, los puntos exactos, los ceros del octeto y que W = 0 aguanta hasta 11 campos y se rompe a 12. Comprobación: las 39 paridades distintas ya estaban en R7520 a R7527, y los coeficientes de tres y cuatro campos son los guardados.

## Página para el propietario

**Paso 1. Qué se busca.** M1 da justo nuestras doce fuerzas. Le faltaba un freno: una fuerza oculta que, al hacerse fuerte a baja energía, ponga la masa de las supercompañeras. El freno es la SU(3) oculta. Hay que dejarla entera y dar masa a las siete parejas de partículas que la sienten. Si una sola queda sin masa, el freno se para.

**Paso 2. El protón.** Una paridad es una regla de signos que impide que el protón se rompa deprisa. La lista completa de M1 tiene 184.

- 156 permiten un espacio en equilibrio con solo nuestras fuerzas y la SU(3).
- De ellas, 39 son distintas en lo que importa.
- En 30 queda sin masa alguna pareja oculta, por muchos campos que se usen.
- *Quedan 9.* (*cuenta de cargas, completa*)

**Paso 3. El equilibrio.** En tres de esas nueve hay puntos donde todas las fuerzas sobre los campos se anulan a la vez. Hacen falta entre 22 y 31 campos encendidos. En las otras seis no salió ninguno en unos cientos de intentos, y eso no prueba que no lo haya.

**Paso 4. El octeto.** Es una partícula extra con color que ayuda a que las tres fuerzas se encuentren. Había dicho que debía pesar 2·10¹⁰ GeV. *Era demasiado estricto.* Lo que cuenta es la media geométrica de su masa y la de la pareja extra de quarks Q: unos 5·10¹³ GeV. En los dos mejores puntos las dos salen entre 2 y 5·10¹³ GeV sin haberlas ajustado.

**Paso 5. ¿Se encuentran las fuerzas?** Cada fuerza pide un valor de 1/α en la cuerda, y el freno pide el suyo. Deberían ser cuatro números iguales. En el mejor punto, sin mover nada:

| Hipercarga | Débil | Color | Freno |
|---|---|---|---|
| 18.4 | 19.1 | 17.3 | 16.4 |

Se separan 2.7. Casi, pero no. Las masas dependen de coeficientes de choques de cinco a ocho campos que nadie ha calculado, y aquí valen 1. Si cada masa puede cambiar un factor 1.5, la separación mínima baja a 1.2. Con un factor 3, a cero. *Hoy no se puede decir ni que encaja ni que falla.*

**Paso 6. El número pequeño.** El freno necesita además una constante diminuta, W. En estos puntos:

1. con choques de hasta 11 campos, W es exactamente cero;
2. a 12 campos aparece el primer choque que la rompe;
3. a 16 campos, el segundo.

Es lo que pedía Construcción 10: dos choques largos que se frenen uno a otro. El de 12 campos vale 5·10⁻⁸ por su coeficiente. El freno pide de 10⁻¹¹ a 4·10⁻¹⁰, así que basta un coeficiente de 0.0003 a 0.009. *El tamaño es una estimación. Falta demostrar que los campos se paran ahí.*

**Qué se eligió y qué salió.** Elegidos: M1, la paridad, el conjunto de campos y una pareja de Higgs ligera, puesta a mano. Salieron: la SU(3) sin materia ligera, la masa del octeto y de Q, y los 12 campos.

## A. Paridades (paso 1 del encargo)

- `parities` (`numerical`, lista completa): 184 paridades de materia; 156 admiten D = 0 con doce direcciones rotas y la SU(3) entera; 24 dejan una carga de más; 4 no admiten D = 0. Con la fuerza oculta libre serían 183. M1 no tiene en su lista trialidad bariónica ni B + L − 2Y.
- `rules` (`numerical`): de 8192 caracteres de orden 2 salen 4096 conjuntos distintos; 3860 admiten D = 0 y 3609 además rompen las doce direcciones. Una regla de orden 4 se reduce aquí a su cuadrado (`heuristic`). No se miraron las de tipo R ni la lista de orden 3.
- `orders` (`numerical`, cotas por clases de cargas, a cualquier orden): de las 39, 17 dejan una pareja oculta sin masa, 9 dejan dos, 2 tres, 1 cuatro y 1 cinco. Pasan las paridades 2, 3, 12, 72, 76, 77, 78, 79 y 92 (numeración de `allorders_labels.py`).
- `allon`: en esas nueve cada pareja oculta tiene ya un producto con seis valores o menos.

**El número n con la paridad.** El mínimo por cargas era 7 valores, uno por pareja. En los puntos el coste real es 14 a 15 en la paridad 79 (1, 1, 1, 2, 2, 2, 6). El freno pide allí 1/α entre 14.5 y 17.1, por debajo del techo de 20.9 a 23.1 de build-anombrake. No se calculó el techo óptimo de cada paridad con F = 0.

## B. Lo que piden las fuerzas (paso 2)

Un lazo, `forces` (`numerical`; supercompañeras de color a la masa que da el freno).

- Las parejas d y L entran en la condición de encuentro solo por su diferencia.
- Con q y t los logaritmos de Q y del octeto (igual al del triplete), entre 2π, la condición es q + t ≈ 3.
- Media geométrica: 4·10¹³ GeV con todo a 10⁸ GeV; 9·10¹³ con los gauginos del freno; de 1.7·10¹³ a 1.2·10¹⁴ al ir la escala de 10⁹ a 4·10⁷.

**Corrección de build-anombrake:** el octeto a 2·10¹⁰ GeV suponía la pareja Q en la escala de la cuerda.

Octetos: hay uno, y queda. No se encienden campos con color, así que ningún bosón se lo come.

## C. Los puntos (paso 4)

`walk` busca D = F = 0 con W exacto a tres y cuatro campos. Las partidas son aleatorias, así que no es una lista completa. Un valor menor que 0.003 se apaga y se resuelve otra vez. Error de las ecuaciones: 3·10⁻¹⁶ o menos. Columnas: lo que pide cada una, sin mover nada, a 10⁸ GeV.

| Paridad | Campos | Hipercarga | Débil | Color | Freno | Separación | La misma, masas × 1.5 | El top puede ser ligero |
|---|---|---|---|---|---|---|---|---|
| **79** | **27** | 18.4 | 19.1 | 17.3 | 16.4 | **2.7** | 1.2 | sí |
| 79 | 25 | 18.6 | 19.9 | 17.3 | 16.8 | 3.1 | 1.5 | sí |
| 79 | 25 (segundo) | 19.3 | 21.6 | 19.0 | 17.1 | 4.5 | 3.0 | sí |
| 79 | 22 | 17.7 | 17.6 | 13.0 | 14.8 | 4.7 | 3.7 | sí |
| 79 | 22 (segundo) | 18.3 | 20.9 | 18.0 | 15.7 | 5.2 | 3.7 | sí |
| 79 | 28 | 19.9 | 22.7 | 20.5 | 15.6 | 7.1 | 5.5 | sí |
| 2 | 30 | 20.1 | 21.8 | 18.5 | 14.8 | 7.0 | 5.4 | sí |
| 79 | 31 | 20.7 | 23.2 | 22.5 | 14.5 | 8.7 | 7.2 | sí |
| 2 | 24 | 17.5 | 20.6 | 14.6 | 7.8 | 12.8 | 11.3 | sí |
| 77 | 29 | 20.5 | 24.0 | 21.8 | 7.4 | 16.6 | 15.1 | no |
| 2 | 28 | 19.0 | 22.3 | 19.3 | 3.4 | 18.9 | 17.3 | no |
| 2 | 25 | 18.7 | 21.6 | 18.2 | 1.6 | 20.0 | 18.5 | no |

- **Los menos campos:** 22 en la paridad 79 y 24 en la 2.
- **El margen × 1.5** deja moverse a cada masa por separado, todas en el sentido favorable. Es la mejor separación posible, no la probable. Con × 3 llega a cero en los dos primeros.
- **Moverse por las direcciones libres** (8 a 20 reales): el segundo de 25 campos baja a 3.0, y el de 27 a 2.0. Es una búsqueda local.
- **El top** (`numerical`): su acoplo es directo, sin ningún valor delante, y su Q no se mezcla con la pesada. *No* quiere decir que su Higgs pese miles de veces más que las otras parejas, así que ajustar una pareja ligera no le daría masa. *Sí* quiere decir que la masa de su Higgs no supera a la menor de las otras cinco. Esa ligereza se impone a mano y no se calculó la masa del top.
- **Productos solos** (cinco y seis campos): ninguno en la paridad 79 ni en el punto de 24 campos. Sí en el de 30, 28 y 25 de la paridad 2, y en la 77: esos quedan en duda.

**Choques de signo.** Varios conjuntos que pasan todas las cuentas de cargas no tienen solución: dos ecuaciones piden el mismo cociente con signos opuestos (`numerical`). Contar no basta en M1.

## D. Ceros exactos (paso 3)

`zeros` aplica la regla exacta de R7972 al producto que manda en cada pareja; si es cero, pasa al siguiente. Control: en 152 choques neutros que la tabla exacta da distintos de cero, la regla no dice "cero" ninguna vez.

- **Octeto y triplete:** en tres puntos (los dos de 25 campos y el de 27) sus tres productos de seis valores son *cero*. La masa sale entonces de ocho valores. En el primero de 25 y en el de 27 el producto del octeto pasa la regla; en el segundo de 25 no hay prueba. Para el triplete no se probó.
- **Las parejas d:** caen hasta 33 productos por punto. En el segundo punto de 25 y en el de 27 una pareja d queda sin producto de ocho valores o menos.
- **La materia oculta:** ningún producto que mande es cero.
- **La Q extra:** su producto tiene cuatro o más campos de media vuelta. Ahí la regla no decide.

Con los ceros dentro la lectura publicada aquí era errónea; la correcta está en build-m1world, sección A.

La regla de un triángulo por plano (build-true61) no llega a los productos que mandan en Q, L y parte de d. *No se hizo ninguna integral.*

## E. Dónde se rompe W = 0

`late` usa la cuenta de build-longweak sobre los campos encendidos (`numerical`, a cualquier orden, cada paso con óptimo demostrado).

- En once de los doce puntos existe un peso común hasta 11 campos: W = 0. *El primer choque que lo rompe tiene 12.* En el de 31 campos tiene 10.
- En la paridad 79, el de 12 pesa 2.5 veces lo que pesan los cortos y el siguiente, de 16, pesa 4. El segundo de 22 campos es igual. En el primero de 22 el mayor es ya el de 16.
- Es más de lo que da M1 con todos los campos pares encendidos (5 a 11).

Producto de los valores x = 4|φ|/M_P, el mayor de cada clase:

| Punto (paridad 79) | 12 campos | 16 campos |
|---|---|---|
| 27 campos | 5·10⁻⁸ | 8·10⁻¹⁰ |
| 25 campos | 4·10⁻⁸ | 6·10⁻¹¹ |
| 25, segundo | 2·10⁻⁷ | 3·10⁻⁹ |
| 22, segundo | 6·10⁻⁹ | 1·10⁻¹⁰ |

La ventana de build-m1late es W de 1.6·10⁻¹¹ a 4·10⁻¹⁰ M_P³, con fuerzas de 0.002 a 0.09. Con ellas, los puntos de 27 y 25 campos dan de 8·10⁻¹¹ a 4·10⁻⁹: la parte baja cae dentro (`heuristic`).

**Límite serio.** Un solo choque que rompe el peso deja W en cero al equilibrarse. Tienen que competir el de 12 y el de 16. En estos puntos el de 12 gana por 60 a 700 veces, así que los campos se moverían antes de parar. No está resuelto.

## F. ¿Del punto o de la cuerda?

**Del punto, y sin decidir.** Paridad, materia oculta, D = F = 0 a cuatro campos y masa de Q y del octeto: pasan. Lo primero que no pasa es el encuentro de las cuatro condiciones, por 2.7 con coeficientes 1. La incertidumbre del freno solo es de ±1.

**Límites.** Un lazo. Coeficientes 1 en masas de tres o más valores. F de cinco campos en adelante sin resolver: los choques de 6, 8 y 9 campos conservan W = 0, pero mueven el punto y podrían quitarlo. Término cinético simple, y hay valores x de hasta 0.5, donde ya se corrige. Protón de dimensión cinco, bottom y tau no calculados.

## Títulos propuestos para el registro

- R17867 (`numerical`): 156 de las 184 paridades de materia de M1 admiten D = 0 con solo nuestras fuerzas y la SU(3) oculta; 39 son distintas.
- R17868 (`numerical`): en 30 de esas 39 alguna pareja oculta no tiene masa a ningún orden; pasan nueve.
- R17869 (`numerical`): con el contenido de M1 las fuerzas piden la media geométrica de Q y octeto cerca de 5·10¹³ GeV; corrige el octeto a 2·10¹⁰.
- R17940 (`numerical`): doce puntos de M1 con D = F = 0 exacto a cuatro campos, SU(3) oculta entera y todas las parejas con un producto permitido; de 22 a 31 campos.
- R17941 (`numerical`): hay conjuntos permitidos por cargas que no tienen F = 0 por choque de signos.
- R17942 (`heuristic`): el mejor punto separa las tres fuerzas y el freno en 2.7; con masas libres en un factor 1.5, en 1.2 como mínimo.
- R17943 (`numerical`): los productos de seis valores del octeto son cero en tres puntos y su masa pasa a ocho valores.
- R17944 (`numerical`): en once de los doce puntos W = 0 está forzado hasta 11 campos y se rompe a 12.
- R17945 (`heuristic`): el choque de 12 campos tiene el tamaño que pide el freno si su coeficiente está entre 0.0003 y 0.009.

Libres: R17946 a R17949 y R17970 a R17979.

## Siguiente paso exacto

En la paridad 79 con 27 y 25 campos: añadir a F los choques de 6, 8 y 9 campos, y los de 12 y 16, y ver si los campos se paran con W distinto de cero. Es una cuenta de pesos antes que de números. Si se paran, calcular el coeficiente del producto que da masa a Q (seis valores): es el que más mueve el encuentro.

**Archivos.** `scripts/build_m1su3.py`, `data/build_m1su3.txt` (salidas), `data/build_m1su3_sets.json` (paridades, conjuntos, valores de los campos y choques que rompen W = 0).
