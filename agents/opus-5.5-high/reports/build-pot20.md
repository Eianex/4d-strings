**Qué se ha construido:** el potencial de D20 (string 10:0) y de su gemela 9:0 para sus 318 campos: término D de todas las fuerzas, término F con los productos de tres campos y sus signos exactos, y las masas de un lazo.
**Qué predicción cambia:** el punto de D20 con fallo 0,1 a 0,2 no vale: cuesta energía ya sin lazos. **9:0 tiene un punto con D = 0 y F = 0, un top y fallo 0,10 a 0,20: pasa a ser la mejor de las dos.** Pero ninguna se queda sola en su punto: los campos se apagan. Con sus campos neutros sueltos, D20 acaba rompiendo el color.
**Qué es nuevo y qué es comprobación:** nuevo, que los puntos anteriores no miraban F; los puntos limpios; y el fondo de los dos potenciales. Comprobación: V no cambia al girar los campos con las fuerzas de la cuerda.

# build-pot20: ¿aguanta D20 en su propio punto?

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18330 a R18349, solo propuestas. Un autor, sin lector. La sección A se subió antes de calcular (a5f4c55e) y no se ha tocado.

## Para el propietario

**Paso 1. La pregunta.** Hasta ahora elegíamos qué campos de D20 están encendidos. Una cuerda de verdad lo decide sola: los campos ruedan hasta donde la energía es menor. ¿Se quedan donde los pusimos?

**Paso 2. La energía tiene tres partes.** Sea φ el valor de un campo.

1. *D:* las cargas encendidas deben sumar cero. Si no, hay una energía positiva, como φ⁴.
2. *F:* si tres campos pueden chocar entre sí, encender dos ya cuesta energía, también como φ⁴.
3. *Un lazo:* la masa cuántica de cada campo, m² por φ². Puede ser positiva o negativa.

El acoplamiento g sale como factor común. *El resultado no depende del dilatón, a este orden.*

**Paso 3. El fallo que faltaba por ver.** Los puntos anteriores cumplían D = 0. Nadie miraba F. En el punto de 35 campos hay 11 choques de tres con los tres encendidos. La energía es al menos 2 g² φ⁴, sin lazos. **Ese punto no es un vacío.**

**Paso 4. Puntos limpios, con D = 0 y F = 0.** Los he buscado dentro de los mismos campos:

| Punto | Campos, antes → limpio | Fallo de las fuerzas, x = 0,3 / 0,6 |
|---|---:|---:|
| 10:0, el de 42 | 42 → 25 | **2,9 / 2,6** |
| 10:0, el de 31 | 31 → 23 | 1,0 / 0,9 |
| **9:0, el de 45** | **45 → 35** | **0,20 / 0,10** |
| 9:0, D9 de build-fam20 | 37 → 31 | 2,8 / 0,8 |

*El mejor punto de D20 se pierde; le queda uno en el borde, con 0,9. El de 9:0 se queda*, con un solo top y ninguna pareja por debajo de 1 TeV.

**Paso 5. ¿Se sostiene solo?** Hay una regla sencilla. Si un punto está en equilibrio, la media de m² de los campos encendidos tiene que ser *negativa*: algo debe empujar hacia fuera, porque D y F solo empujan hacia dentro. Las medias:

- 10:0: +0,031
- 9:0: +0,008

**Son positivas: los campos se apagan.** En 9:0 el empuje es cuatro veces menor. La dirección más favorable, de seis campos, parecía dar cero. La he calculado más fina: +0,0012 ± 0,0005. *También se apaga, pero por muy poco.* Así que x sigue siendo un número elegido.

**Paso 6. ¿Dónde acaban si se los deja solos?** He dejado libres los 124 campos neutros. Algunas parejas corren sin freno hasta el tamaño de la cuerda. Ahí pongo una pared, porque mi fórmula ya no vale; he probado tres alturas, y la tabla es la de en medio. Los signos del color y de los Higgs son los mismos en las tres.

| En el fondo | 10:0 (D20) | 9:0 |
|---|---|---|
| fuerzas que quedan | las nuestras con SU(4) y SU(2)_R enteras, SU(8), dos SU(2) y una U(1) | las nuestras con SU(4) y SU(2)_R enteras y SU(8), sin nada más |
| (4,2,1), con color | **tres negativos** | positivos, casi cero |
| (6,1,1), con color | positivos | **uno negativo** |
| Higgs | los 7 pares negativos | los 7 pares negativos |
| los que rompen SU(4) | dos negativos | tres negativos |

En D20, esos tres (4,2,1) son justo los que no tienen pareja, y ningún choque puede darles masa. **El fondo de D20 rompe el color.** En 9:0 el (6,1,1) sí tiene pareja posible, con dos campos. *Ahí no está decidido.*

**Paso 7. Y si se suelta todo.** También se encienden los Higgs y campos con color. La fuerza débil se rompe a unos 10¹⁷ GeV. Ese fondo no es nuestro mundo, en ninguna de las dos.

**Lo que significa.** No mata las cuerdas: mata la idea de que estos puntos se sostengan solos con un lazo. Hace falta otra fuerza que los sujete. *Elegidos siguen siendo: qué campos se encienden y x.* Lo que sí sale sin elegir es el tamaño de los campos que frenan: φ de 0,1 a 0,2 M_s. Eso equivale a x de 0,1 a 0,15 en nuestras unidades, algo por debajo de los 0,3 a 0,6 que usábamos (`heuristic`).

## 1. El potencial (`symbolic`; controles `numerical`)

`build_pot20.py`, orden `signs`. Hay 636 escalares corrientes, 318 campos con su conjugado. Los otros 128 son los ochos del sector de división y quedan fuera.

- Productos de tres campos: 416. Los signos salen del cociclo de la red (izquierda; derecha; imagen), que es entera y par.
- **Control 1:** los productos no cambian bajo las 39 raíces que mueven campos (10⁻¹⁷).
- **Control 2:** V no cambia con giros finitos de tres SU(2), 16 cifras.
- *El tamaño g* de cada producto sale de que son tres exponenciales sin integral, el mismo choque que el de una fuerza con su compañera. No lo he comprobado con una amplitud de cuatro campos.
- **La mano oculta de S.** S (67, 70, 78 y 87) *tiene mano corriente*, la misma que los demás. La regla de build-copy23 no hace falta: solo los ochos nacen sin mano. La condición D = 0 de build-end8 tenía el signo bueno.

**Regla de equilibrio** (`symbolic`). D y F son de cuarto grado y el lazo de segundo. En un punto parado, 4 V₄ + 2 Σ μu = 0, luego Σ μu = −2 V₄, nunca positivo. *Vale para cualquier tamaño de los campos mientras valgan los tres términos.*

## 2. F en los puntos conocidos (`numerical`; órdenes `flat`, `zero`, `left` y `sharp`)

| Punto | Parejas encendidas dentro de un producto | Energía mínima ÷ g², con φ² entre t/4 y t |
|---|---:|---:|
| 10:0, 35 campos | 33 | 2,06 t² |
| 10:0, 42 campos | 42 | 2,62 t² |
| 10:0, 31 campos (build-end8) | 22 | 1,51 t² |
| 9:0, 30 campos | 27 | 1,77 t² |

*Ceros exactos de D y F dentro de cada lista*, con cancelaciones entre productos, desde comienzos al azar:

| Lista | Búsquedas | Mayor rango de U(1) rotas (de 10) | Con los que rompen, ¿no queda fuerza de más? | Pendiente |
|---|---:|---:|---|---:|
| 10:0, 42 | 40 | 9 | sí, 7 ceros | 0,031 |
| **10:0, 31** | 20 | **10** | sí, con 23 campos | 0,024 |
| F20 (10:0) | 12 | 9 | sí | 0,033 |
| F40 (10:0) | 12 | 8 | **no: sobra una U(1)** | 0,010 |
| **9:0, 45** | 40 | **10** | sí | **0,008** |
| D9 (9:0) | 12 | 10 | sí | 0,019 |

- El cero de 9:0, refinado: D y F menores que 10⁻¹⁵ (doble precisión).
- En 10:0 con 42, nueve campos no aparecen en ningún cero: 96, 553, 580, 588, 590, 599, 601, 624 y 658. *Por ahí se pierde el fallo bueno.* He mirado las fuerzas en tres de los siete ceros: fallo 2,6, 3,4 y 2,7 con x = 0,6.
- En 9:0 los 35 valores no son iguales: φ² va de menos de 0,0001 a 0,19 de la suma. Las fuerzas se han contado con el mismo x para todos. *Falta contarlas con los valores de verdad.*
- **Para build-point20, build-nu20 y los que usen estas listas: añadid F = 0 al filtro.** F40 cae; D9 pasa.

## 3. Lo que sale en 9:0 (`numerical`)

Punto limpio: campos 20, 21, 23, 24, 25, 46, 47, 49, 50, 51, 439, 456, 539, 557, 563, 568, 608, 610, 624, 625, 632, 634, 635, 636, 643, 645, 646, 648, 674, 675, 679, 681, 686, 696 y 698; rompen cinco. Fuerzas: color, débil, hipercarga y SU(8). M_R = 1,6 a 2,5 · 10¹³ GeV. Top 0,83 a 0,94.

Dirección casi plana: 568, 635, 636, 674, 675 y 679. Con las masas de la tabla la media es −0,0001 a −0,0002. Afinada (`fine 9 0`): +0,0002 con la malla de z más fina y +0,0003 con la cola en 3,5; extrapolando las dos, **+0,0012 ± 0,0005** (`heuristic` la extrapolación). Rompe cuatro U(1) de las diez; *quedan fuerzas de más*. Los demás campos del punto cuestan energía de un lazo.

## 4. El fondo (`numerical`; orden `bottom`)

| Cuerda y campos sueltos | Pared en φ² | V ÷ g² | (4,2,1) menor | (6,1,1) menor | Higgs menor |
|---|---:|---:|---:|---:|---:|
| 10:0, 124 neutros | 0,03 | −0,015 | −0,023 | 0,050 | −0,037 |
| | 0,1 | −0,044 | −0,034 | 0,042 | −0,073 |
| | 0,3 | −0,110 | −0,037 | 0,036 | −0,095 |
| 10:0, los 42 del punto | 0,1 | −0,010 | −0,014 | 0,034 | −0,053 |
| 9:0, 124 neutros | 0,03 | −0,013 | 0,005 | −0,015 | −0,075 |
| | 0,1 | −0,036 | 0,000 | −0,020 | −0,073 |
| | 0,3 | −0,100 | 0,001 | −0,021 | −0,073 |
| 9:0, los 35 del punto | 0,1 | −0,007 | 0,006 | −0,023 | −0,098 |

Masas al cuadrado en g² M_s², con un error de 0,001 a 0,002.

- *Todas las búsquedas caen en el mismo valor de V*, salvo en 9:0 con pared 0,3, donde hay dos.
- De los 42 del punto de D20 quedan encendidos cinco: 492, 493 (corren), 110, 109 y 620. La pareja no toca a los (4,2,1) ni a los Higgs. **La esperanza de A4, que los protegiera, no se cumple.**
- El desplazamiento D vale hasta 0,08 en el fondo: del tamaño de las masas, como se dijo en A2.
- *Por qué tres (4,2,1) no tienen remedio por F:* hay cinco de una mano y dos de la otra. Cinco menos dos son tres, en cualquier punto.
- **S sigue positivo** con paredes 0,03 y 0,1. Con pared 0,3 y D20 los de SU(8) salen negativos (−0,018): S se encendería, pero ahí la fórmula ya no es fiable.
- Los que rompen SU(4) salen negativos en el fondo. *Es el signo que queríamos*, pero su tamaño sería de 10¹⁷ GeV y no de 10¹³.
- Con todos los campos sueltos: V ÷ g² = −0,13 (10:0) y −0,18 (9:0). Se encienden Higgs, (4,2,1) y (4,1,2). Pocas búsquedas (4 y 3) y valores distintos: *no aseguro que sea el fondo absoluto*.

**Dependencia de g.** Ninguna en los valores, a este orden. V de los campos es g² × número × M_s⁴; con g² = 0,37, −0,016 M_s⁴ en D20, parecido a la energía de vacío de build-loop20 (−0,025).

## 5. Qué queda decidido

1. Muerte 1 de A5: **ocurre** para los 35 campos. Además F no es cero.
2. Muerte 2 de A5: el fondo no es nuestro mundo en ninguna de las dos. No mata la cuerda.
3. La caída del color en D20 no depende de la pared. En 9:0 está abierta.

## 6. Límites

- Las masas de un lazo son las del punto vacío. Con φ² de 0,1 o más cambian en una fracción parecida.
- La pared es un sustituto de los productos de cuatro o más campos. *No es física calculada.* Los signos no dependen de ella en el intervalo probado; los valores de las parejas que corren, sí.
- Esos productos también pueden dar masa a parejas de Higgs y de (6,1,1). No está contado.
- La búsqueda de ceros es al azar y corta. *Que 42 campos no lleguen a rango 10 no está demostrado.* Solo he mirado listas conocidas.
- No he calculado los cinco que rompen dentro del potencial: se ponen pequeños a mano. En 9:0 hay un producto de dos de ellos con un neutro (101, 451, 469), que da una energía del orden de v⁴.
- Frase de la lista de 32 que rompe: la supersimetría del espacio y el tiempo.

## 7. Títulos propuestos

- **R18330** (`symbolic` + `numerical`): potencial de los 318 campos de 10:0 y 9:0, con signos exactos; invariante bajo las fuerzas.
- **R18331** (`numerical`): los puntos de 42, 35 y 31 campos de D20 y el de 30 de 9:0 tienen F distinto de cero: no son vacíos a nivel árbol.
- **R18332** (`numerical`): 9:0 tiene un punto con D = F = 0, solo nuestras fuerzas y SU(8), un top y fallo 0,10 a 0,20.
- **R18333** (`symbolic`): en un punto parado la suma de μu es negativa o cero; los puntos limpios la tienen positiva y no se sostienen a un lazo.
- **R18334** (`numerical`): con los campos neutros sueltos, D20 deja tres (4,2,1) de masa al cuadrado negativa; no depende de la pared entre 0,03 y 0,3.

**R18239 debe llevar la nota de R18331.** Líneas para el mapa: D20, punto de 42 · apartado · F no es cero y su parte limpia falla por 2,6. D20, punto de 23 limpio · en reserva · D = F = 0, fallo 0,9 a 1,0; el fondo de la cuerda rompe el color. 9:0, punto de 35 limpio · candidato · D = F = 0, fallo 0,10 a 0,20; x elegido, no se sostiene solo.

## 8. Siguiente paso exacto

En 9:0, la dirección de seis campos (568, 635, 636, 674, 675 y 679). *Su término φ² es casi cero, +0,001, y por eso manda el siguiente:* el φ⁴ de un lazo. Calcular ese término con la misma integral, ahora con cuatro escalares en vez de dos. Si sale negativo, 9:0 enciende sola parte de su punto limpio y fija x. Si sale positivo, un lazo no basta, y hay que buscar quién sujeta el punto en la fuerza SU(8). Antes de eso, una cuenta corta: las fuerzas y las familias del punto limpio de 9:0 con los valores de verdad en lugar de un x común.

## A. A mano, antes del cálculo

Unidades: M_s = 1. Para cada campo, u = |φ|² es su valor al cuadrado, p su vector de cargas de la izquierda (p² = 2) y μ su masa de un lazo de build-loop20, m² = g² μ. Cada campo se escribe con su mano buena; su conjugado no cuenta aparte.

### A1. El potencial, término a término

    V ÷ g² = ¼ |Σ p u|²  +  Σ |F|²  +  Σ μ u

1. **Término D** (`symbolic`). En SU(2) la raíz mide √2 y la carga T₃ de un doblete es 1/2; luego T = p ÷ √2 y ½ g² T² da g²/4. Vale también para las cargas de las fuerzas no abelianas; las direcciones fuera de la diagonal se anulan con la lista de 35 campos.
2. **Término F** (`symbolic`). Un producto de tres campos sin cambio de forma es una suma de tres exponenciales: su tamaño es 1 o 0. En la normalización de arriba el choque es exactamente g. *No hay número que elegir.* Con cuatro campos o más hay una integral y una potencia de 1/M_s; eso no lo calculo, solo miro si está permitido.
3. **Un lazo** (`numerical`, error 0,001). Las μ ya llevan dentro el término de la U(1) anómala, en su parte de contacto. *No hay que sumarlo otra vez.*
4. **No está:** el cambio de las μ cuando los valores son grandes, que es una fracción del orden de u.

### A2. Lo que sale antes de calcular

- **g desaparece.** Los tres términos llevan g². Los valores salen en unidades de M_s y no dependen del dilatón, salvo en potencias mayores. *Si un campo se para por su término D, u es del orden de 2|μ| ÷ p² = |μ|: φ de 0,1 a 0,26 M_s.* Ese tamaño no se elige.
- **Un campo con D = 0 no siente freno.** En una dirección con Σ p u = 0 y sin F, V = Σ μ u es una recta. Si la pendiente es positiva, la dirección se apaga; si es negativa, corre hasta valores del orden de M_s. *No hay término medio a este orden.*
- **El desplazamiento.** Si d = ½ Σ p u no es cero, todo otro campo cambia su masa: μ → μ + p · d. Es del tamaño de las μ.

### A3. El signo del término anómalo

En la cuerda con supercompañeras el término anómalo obliga a encender campos de carga contraria, porque D no puede ser cero sin ellos. En D20 es una parte de μ, y la otra parte, sin supercompañeras, es igual de grande. *Ya no obliga.* Lo que decide es el signo de Σ μ u en cada dirección con D = 0.

### A4. Los 35 campos: lo que espero

build-loop20 dio, para los 42 campos con los valores más iguales, una media de μ de +0,033. Con los 35 espero lo mismo. Entonces la dirección del punto tiene pendiente positiva: **espero que el punto no se sostenga y los campos se apaguen**, salvo la pareja 492 y 493 (−0,0435 cada uno), que corre.

¿Arrastra esa pareja a otros?

- *Por D:* no. Tiene D = 0 por sí sola y no desplaza nada.
- *Por F:* al revés. Si 492 entra en un producto de tres con i y j, les da masa +u. Con u mayor que 0,05 gana a cualquier μ negativa. **La pareja apaga a los que toca.** Pregunta clave: si toca a los (4,2,1) y a los Higgs, que eran los peligrosos.

### A5. Qué lo mata, dicho antes

1. **El punto de 35:** si la pendiente Σ μ u es positiva en todas las direcciones con D = 0 que encienden los 35 a la vez, *no es un mínimo ni un punto parado*. x queda elegida a mano y el punto cae como vacío de D20 a este orden.
2. **D20 entera:** si en el fondo del potencial se enciende un campo con color o un Higgs (1,2,2) con valor del orden de 0,1 M_s, el fondo no es nuestro mundo. Que el fondo no lo sea no mata la cuerda: puede haber otra región. Lo diré así.
3. **Nada muere** si la pareja que corre deja positivos a todos los de color.
