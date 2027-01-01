> **Nota del 1 de enero de 2027, de build-choose.** El umbral −0,71 es el caso de un (2;8), q = 1/4, de la regla general K < −√(2q). Ver [build-choose](build-choose.md), apartado C.

**Qué se ha construido:** el camino cuesta abajo de la cuerda 9:0 sin elegir nada: los campos neutros, los dobletes de la división y los campos con color, todos sueltos a la vez, con D, F, un lazo y los frenos.
**Qué cambia:** *el vacío propio de 9:0 no es nuestro mundo.* Los seis campos no se paran en su freno: con φ = 0,24 M_s entra un doblete débil y la energía cae hasta el tamaño de la cuerda, donde la fórmula acaba. 10:0 tiene la misma caída. Sale una prueba barata, de un solo número, para la cuerda siguiente.
**Nuevo y comprobación:** nuevo, que la energía *clásica* de cuarto orden cae sin fondo con esos dobletes, la regla K < −0,71, la lista de direcciones y el cierre SU(2) débil con SU(2) oculta. Comprobación: la masa media de los seis y el umbral 0,36, que ya dio build-phi4.

# build-own: el vacío que elige la propia cuerda 9:0

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18403 a R18409 y R18440 a R18449, solo propuestas. Un autor, sin lector. *La sección A se escribió y se subió antes de calcular (408acbcc) y no se ha tocado; sus correcciones están en el apartado 1.*

## Para el propietario

**Paso 1. El cambio de pregunta.** Hasta ahora elegíamos qué campos se encienden y mirábamos si se quedaban quietos. Ahora suelto todo y miro adónde va la cuerda sola. Es como soltar una bola en un valle.

**Paso 2. Los seis no eran los primeros.** En 9:0 hay más de 1500 combinaciones mínimas de campos que un lazo enciende. La más fuerte es de cuatro campos y empuja 17 veces más que los seis. *Con los seis o con ella, el final es del mismo tipo.*

**Paso 3. Cada combinación trae su freno.** Una combinación que no cuesta energía es lo mismo que un producto de campos sin carga. Ese mismo producto es el que la frena. Casi todas se frenan con productos de cuatro campos.

**Paso 4. El freno no sirve.** La cuerda tiene además unos escalares que nacen del paso que quita las supercompañeras. Son dobletes de la fuerza débil. Llamo φ a un campo neutro y χ a uno de esos dobletes. Su energía de árbol es

    V ÷ g² = ½ · φ⁴ + ¼ · χ⁴ + K · φ² · χ²

Los dos primeros términos suben. Si K es negativo y grande, gana el tercero. La cuenta es la de siempre: la suma baja sin fondo cuando

    K < −1 ÷ √2 = −0,71

En 9:0 hay parejas con **K = −1,24**. *Con ellas la energía baja para siempre, a este orden.* El freno de los seis no actúa, porque basta con apagar uno de los seis y seguir bajando con los demás.

**Paso 5. Qué se rompe primero.**

| Suma de φ² de los seis | Qué pasa |
|---:|---|
| cualquiera | un campo con color, el 446, ya es inestable |
| 0,36 (φ = 0,24 M_s) | se enciende el doblete débil |
| desde ahí | caída hasta el tamaño de la cuerda |

**Paso 6. Qué queda.** Si congelo el color y dejo caer lo demás:

- El color y la hipercarga siguen enteros.
- La fuerza débil no desaparece: *se ata a un trozo de la oculta*. SU(8) se parte en SU(2) y SU(6), y la SU(2) débil y la oculta se vuelven una sola.
- Esa fuerza débil nueva es la mitad de intensa. Nuestras tres fuerzas dejarían de juntarse.

Si suelto también el color, se rompe.

**Paso 7. Qué decisión permite tomar.** 9:0 y 10:0 sirven como talleres, pero no tienen su vacío propio en nuestro mundo. Para la cuerda siguiente hay una prueba de un minuto, *antes* de buscar puntos: que ningún escalar de la división tenga K menor que −0,71 con un campo neutro. La causa es un estado de la cuerda demasiado ligero, a 1/6 del primer nivel.

## 1. Correcciones a la sección A

- **A1** es cierta, pero olvidaba los escalares de la división. El freno solo para a los seis si los seis siguen encendidos.
- **A2:** esperaba decenas o cientos de listas. Son 1518, y no todas llevan el 679.
- **A3:** temía que no quedara regla discreta. Con los seis no queda ninguna propia, y además sobran cinco U(1).
- **A5** decía que decidía el color. Deciden dos cosas: el color, a un lazo, y los dobletes, a nivel árbol. *La segunda es mayor.*
- En build-hold dije que los seis se paran en 0,55 M_s. **Falso con los dobletes sueltos.** R18399 solo vale con ellos congelados.

## 2. Las direcciones (`numerical`; `build_own.py lists`, `brakes`, `left`)

- **La media de los seis** (−0,0023 ± 0,0006 aquí, −0,0025 ± 0,001 en build-phi4, el mismo método y dos líneas): confirmada. No la repito.

| | 9:0 | 10:0 |
|---|---|---|
| campos neutros; cargas | 124; 10 | 124; 10 |
| listas mínimas con media negativa | **1518** | **1948** |
| la más fuerte | 595, 644, 679, 687: **−0,040** | 492 y 493: −0,044 |
| campos por lista | 4 a 11 | 2, y 5 a 11 |

- *Casi cerrada:* quedaron 14 ramas sin mirar de 25 835, y 15 de 17 902. La lista no incluye puntos donde dos productos se cancelan entre sí.
- **8:0 y 11:0:** no las he hecho. No tienen calculadas las masas de un lazo, y son media hora cada una.
- **Frenos en 9:0.** Productos neutros permitidos: 1462 de orden 4, 2105 de orden 5 y 58 873 de orden 6. De las 1518 listas, 1493 tienen freno de orden 4, 4 de orden 5, 17 de orden 6 y 4 ninguno hasta 6.
- Los seis y el grupo de cuatro comparten 595 y 679. *No se excluyen.*

**Cargas que quedan con los seis:** rango 5 de 10, así que sobran cinco U(1), y ninguna regla discreta aparte. N30 da rango 10 y una regla exacta de orden tres. **La regla de orden tres de N30 no la eligen los seis:** está dentro de las cinco U(1) que dejan enteras, junto a otras muchas. Por cargas, entonces, los seis no separan familias ni dicen nada del charm ni de los neutrinos. Top: no lo he contado en este punto.

## 3. Los dobletes de la división

Son cuatro especies de (1,2,1;8), con masa de un lazo +0,088. Uso la amplitud exacta de cuatro escalares a momento cero de build-phi4, con dos usos nuevos.

- **Control.** En 59 parejas de escalares corrientes, la amplitud da D + F del potencial conocido, con error 2 · 10⁻⁸. `numerical`
- **El cuarto orden de los dobletes entre sí es solo D.** La diferencia es 0,000 en las parejas de las cuatro especies y en cuatro mezclas. `numerical`
- **El de doblete con neutro no.** Además de D hay un resto E. En cuerdas con supercompañeras E es |F|², nunca negativo. *Aquí llega a −1,66.* `numerical`

| Producto de cargas p · p | E |
|---:|---|
| 0; ± 1/3; ± 2/3 | 0 |
| ± 1/6 | 0 a +0,33 |
| ± 1/2 | −0,5; 0; +0,5 |
| ± 5/6 | −1,66 a −0,85 en 12 de 18 parejas; 0 en las otras 6 |

*De dónde sale.* Con p · p = 5/6, las dos partículas se juntan en un estado de la división con masa² = 4 · (1/6) = 0,67 M_s². Intercambiar un estado pesado siempre baja la energía, y este pesa poco. `symbolic` la masa; `heuristic` que sea la causa única

**La regla.** Para un neutro y un doblete con sus dos componentes iguales, V₄ = ½u² + ¼v² + K u v, con u y v los cuadrados. Baja sin fondo si K < −1 ÷ √2. `symbolic`

| | parejas con K < −0,71 | K menor |
|---|---:|---:|
| 9:0 | 6 de 496 | −1,24 |
| 10:0 | 4 de 496 | −1,24 |

**Mínimo de V₄ con suma de φ² = 1** (`numerical`, cinco búsquedas cada uno):

| Campos sueltos | sin dobletes | con dobletes |
|---|---:|---:|
| los seis | 0 | **−0,135** |
| los 30 de N30 | 0 | −0,135 |
| los 124 neutros | 0 | −0,162 |

*Y desde el punto vacío.* Con 595 y un doblete, la barrera es de solo 0,004 g² M_s⁴, con φ cerca de 0,35. Cualquier punto de N30, también los que tienen los dobletes positivos, está como mucho en un hoyo, no en el fondo. `heuristic`

## 4. La caída desde los seis

`down`, `sizes`, `colour`. Tope en φ² = 0,3, porque más allá el estado de 0,82 M_s ya no se puede ignorar.

| Sueltos | V ÷ g² | Qué queda |
|---|---:|---|
| los seis, sin dobletes, λ = 1, sin tope | −0,014 | color, débil, SU(8); φ de 0,49 a 0,65 |
| **los seis y los dobletes** | **−0,25** | color, SU(2)_R, SU(2) atada, SU(6); 46 y 610 se apagan |
| los seis y el color, sin dobletes | −0,034 | el color se rompe; también el (4,2,1) |
| los neutros y el color, sin dobletes | −0,11 | el color se rompe |
| los seis, los dobletes y el color | −2,0 | el color se rompe |

- **El freno no cuenta:** con λ = 0,1, 1 y 10 sale lo mismo, −0,2513. El producto de seis vale cero cuando faltan 46 y 610.
- Los dos componentes del doblete salen iguales, 0,522 y 0,522. *Por eso la SU(2) débil se ata a una SU(2) de SU(8)*, en vez de romperse. El doblete no lleva hipercarga, que sigue entera.
- **Intensidad.** 1 ÷ α débil nueva = 1 ÷ α débil + 1 ÷ α oculta. Si las dos valen lo mismo en M_s, la nueva es la mitad: 1 ÷ α cerca de 68, y nuestra fuerza pide unos 47. `heuristic`, con el número 47 de memoria
- **Color.** Con los seis encendidos, el 446 ya es inestable a cualquier tamaño (build-phi4: −0,028). Cuando caen los dobletes, D llega a 0,5 y arrastra al color mucho más que un lazo.
- **Campo 99:** se cura con los seis solos, según build-phi4. Con los neutros y el color sueltos vuelve a encenderse (0,48).
- *Con los diez campos de build-hold:* el orden cambia, porque allí el tope sustituía a los frenos y los dobletes no estaban. Comparten 52, 595, 673 y 679, que son justo los que siguen encendidos aquí.

## 5. La tabla: sin elegir nada más que la cuerda y g

| | Sale en 9:0 | Nuestro mundo |
|---|---|---|
| tamaño de los campos | el de la cuerda; la fórmula no llega al fondo | |
| color | se rompe | entero |
| fuerza débil | atada a la oculta a la energía de la cuerda | se rompe a 246 GeV |
| fuerzas de más | cinco U(1) con los seis | ninguna |
| familias netas | tres, por anomalía, mientras el color y la débil sigan | tres |
| regla entre familias | ninguna que salga sola | hace falta |
| quark pesado | no contado | uno |

**El rasgo que falla, y el selector.** La cuerda siguiente debe cumplir, por este orden:

1. Ningún escalar de la división con K < −0,71 con un campo neutro. Basta con que no haya estados de la división a 1/6 de nivel en ese choque, o que esos escalares no existan.
2. Las masas de un lazo de los (4,2,1) y (4̄,2,1) que no tienen pareja, no negativas.

*N30 sigue siendo un punto elegido posible solo como hoyo:* con los dobletes positivos y el color curado. build-phi4 no lo ha encontrado.

## 6. El número del producto de seis (punto 4 del encargo)

No lo he calculado. Son tres integrales dobles encadenadas. *Ya no decide:* el freno no actúa.

## 7. Límites

- **El fondo no está calculado.** V₄ vale con φ² bastante menor que 0,67 ÷ g² = 1,8. La caída empieza dentro, en 0,36, y el fondo queda fuera. «Sin fondo» quiere decir «a cuarto orden».
- No he metido como campo propio el estado de 0,82 M_s. Es lo que pondría fondo a la caída.
- Entre dobletes y campos con color solo cuento la parte diagonal. Afecta a la última fila del apartado 4, no al color roto sin dobletes.
- Las masas de un lazo son las del punto vacío.
- Los signos de los productos de cuatro a seis campos son al azar, con tamaño uno; en los resultados con dobletes no importan, y en los fondos con todos los neutros he mirado un solo sorteo.
- Los Higgs (1,2,2) están congelados. Son negativos desde el principio, y eso ya se sabía.
- La amplitud es código de build-phi4; he copiado sin cambios su `build_phi4.py` y su `build_pot20.py` a esta rama. Mis controles usan el mismo código contra el potencial de build-pot20.
- Frase de las 32 que rompe: la supersimetría en el espacio-tiempo.

## 8. Títulos propuestos

- **R18403** (`symbolic`): Every minimal D-flat direction is a neutral product with whole exponents, and that product is its own brake when the right-moving rule allows it.
- **R18404** (`numerical`): 9:0 has at least 1518 and 10:0 at least 1948 minimal neutral sets with D = F = 0 and negative mean one-loop mass squared; the steepest are -0.040 and -0.044 g^2 M_s^2.
- **R18405** (`numerical`): In 9:0, 1493 of the 1518 sets have a first brake of order four.
- **R18406** (`numerical`): The six fields leave five extra U(1)s and no discrete rule of their own; N30 leaves rank ten and one rule of order three.
- **R18407** (`numerical`): The fourth-order tree energy among the doublets of the division is the force part alone.
- **R18408** (`numerical`): Between a doublet and a neutral field there is an extra energy down to -1.66, absent in ordinary pairs.
- **R18409** (`symbolic`): A doublet and a neutral field fall without limit at fourth order if K < -1/sqrt(2).
- **R18440** (`numerical`): 9:0 has 6 such pairs and 10:0 has 4 (of 496), with K down to -1.24.
- **R18441** (`numerical`): The fourth-order tree energy of 9:0 with the doublets is negative in some directions: -0.135 with the six, -0.162 with all neutral fields, on sum phi^2 = 1.
- **R18442** (`numerical`): The six-field brake does not stop the fall, for coefficients 0.1, 1 and 10.
- **R18443** (`heuristic`): In the fall with colour frozen the weak SU(2) is locked to an SU(2) of SU(8), leaving SU(6), at half the strength.
- **R18444** (`numerical`): With the six on and the coloured fields free, colour breaks with or without the doublets.
- **R18445** (`heuristic`): The fall comes from the exchange of a division state of mass squared 2/3 M_s^2.

R18446 a R18449 quedan libres.

## 9. Siguiente paso exacto

**Pasar la regla K < −0,71 a las cuerdas que ya tenemos sin supercompañeras**, empezando por las 13 de SU(5) volteado de build-onesix: `build_own.py rule`, un minuto cada una, una vez adaptado el lector de dobletes. La que pase es la base nueva. Si no pasa ninguna, buscar una división cuyos escalares no tengan fuerza débil.

## 10. Líneas para el mapa

- 9:0, vacío propio · no es nuestro mundo · el color y la fuerza débil caen a la energía de la cuerda.
- Regla nueva: escalares de la división con K < −0,71 · 9:0 y 10:0 no la pasan.
- Los seis campos de N30 · encendidos, pero su freno no los para.

## A. A mano, antes del cálculo

*Lo que ya sabía al escribir:* las masas de build-loop20, los seis campos de build-hold, y el fondo de 9:0 de build-pot20 con sus 124 campos neutros y un tope puesto a mano. Ese fondo tiene 25 campos encendidos y más energía ganada que los seis. **Los seis son la mejor dirección dentro de N30, no de toda la cuerda.**

### A1. Cada dirección trae su producto

Una dirección con D = 0 es una lista de campos con pesos u_i tales que la suma de u_i por su carga es cero. Las mínimas, las que no se pueden partir, tienen pesos en proporción de enteros n_i. Entonces el producto

    φ₁^n₁ · φ₂^n₂ · …

no tiene carga. *Dirección plana mínima y producto neutro son la misma cosa.* Si la regla de la derecha lo permite, ese mismo producto está en W y frena la dirección. Su orden es N = suma de los n_i.

- Con N = 3, el freno es de nivel árbol corriente y la dirección no se enciende: φ muy pequeño.
- Con N mayor el freno llega más tarde: a^(2N−4) = μ g² ÷ (N − 1), con a = g φ y coeficiente uno. N = 4, 5, 6: a = 0,13; 0,24; 0,34 para μ = 0,0023.
- **Un campo de fuera puede frenar antes:** un producto con todos los campos menos uno dentro. Su orden puede ser menor que N.
- Si la regla de la derecha prohíbe el producto y todas sus potencias, la dirección no tiene freno en W: solo la para la cuerda entera.

*Así que la cuerda no elige un tamaño común: elige tamaños mayores para las direcciones largas.* `symbolic`

### A2. Cuántas direcciones habrá

La media de masas de los 124 neutros es positiva, pero la dispersión es mayor que la media. Una lista mínima usa de 2 a 11 campos (diez cargas). Espero decenas o cientos de listas con media negativa, casi todas con el 679 (−0,093) o con otro campo muy negativo. **No espero que los seis sean los primeros.**

### A3. Qué carga puede quedar

Los campos encendidos generan una red de cargas. Las cargas continuas que sobran son 10 menos su rango. Las discretas son la red de todas las cargas dividida por la de los encendidos.

- Si se enciende todo lo que baja, el rango llega a 10 y no queda ninguna fuerza de más. *Eso sería bueno.*
- Pero cuantos más campos, menos regla discreta. N30 tiene una regla de orden tres que es la que separa las familias. **Temo que el vacío propio no deje ninguna**: entonces los nueve quarks y leptones son todos parecidos, los neutrinos pierden su protección y no hay escalera de masas.
- Lo que no depende de la regla: el número neto de familias, tres, y cuántos u tienen choque de primer orden con el Higgs.

### A4. El color

La masa de un campo con color es la suya de un lazo, más el desplazamiento D, más la de árbol. En una dirección plana D = 0, así que *el desplazamiento no cura nada* mientras solo haya direcciones planas. Cura el ajuste fino: cuando las masas empujan fuera de D = 0, D vale del orden de las masas. Y la masa de árbol pide un producto de dos campos con color y uno o dos encendidos.

De los (4,2,1) hay cinco de una mano y dos de la otra: tres nunca tienen pareja. Su signo decide.

### A5. Qué decide

1. *Es nuestro mundo* si quedan solo nuestras fuerzas y SU(8), el color positivo, y una regla que separe familias.
2. *No lo es* si un campo con color sigue negativo después de encender todo lo neutro. El rasgo que falla es el selector de la cuerda siguiente.
3. Los Higgs (1,2,2) son negativos todos. Si se sueltan, rompen la fuerza débil a unos 10¹⁷ GeV. *Ya se sabía; no lo cuento como nuevo.*
