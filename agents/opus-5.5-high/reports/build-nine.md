> **Nota del 1 de enero de 2027, de build-n30.** «Los tres d ligeros son los buenos» vale solo con los 30 campos al mismo tamaño, 0,8. Con los tamaños que piden D = F = 0, el d de la familia del top se ata a un quark nuevo y uno de los tres ligeros pasa a ser de (6,1,1). La vida del protón de R18288 queda sin ese apoyo y hay que repetirla. Ver [build-n30](build-n30.md).

**Qué se ha construido:** un punto de la cuerda 9:0, llamado N30, elegido por cargas. Tiene 30 campos encendidos, D = F = 0 también con S y con los dos campos que rompen, y solo nuestras fuerzas y SU(8).
**Qué predicción cambia:** *9:0 pasa a ser la base, por delante de 10:0.* En un mismo punto (x = 0,8) las tres fuerzas se juntan con fallo 0,02 a 0,10 y los neutrinos salen en 0,03 a 0,07 eV y 0,003 a 0,006 eV, sin depender de M_R. Los tres d ligeros son los buenos y el protón queda a salvo por SU(4). **Falla la escalera de las masas:** el charm sale 50 a 170 veces pesado y el bottom, 7 a 35 veces ligero. Hay además un campo con color de masa al cuadrado negativa.
**Qué es nuevo y qué es comprobación:** nuevo, N30, la condición del neutrino escrita como carga y los nueve neutros que sobran, tres por familia. Comprobación: el punto de 35 campos de build-pot20 ya estaba en build-nu20 y falla en los neutrinos.

# build-nine: la gemela 9:0 elegida por cargas

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18281 a R18289 y R18370 a R18379, solo propuestas. Un autor, sin lector; nivel árbol y un lazo estimado. *La sección A se escribió y se subió antes de filtrar (54b753ef) y no se ha tocado; sus correcciones están en el apartado 1.*

## Para el propietario

**Paso 1. Qué buscábamos.** Un solo punto de la cuerda que dé a la vez tres cosas: que las fuerzas se junten, que pesen los nueve quarks y leptones, y que los neutrinos sean ligeros. Antes, cada punto daba una y perdía otra.

**Paso 2. Cómo pesa poco un neutrino.** El neutrino derecho se junta con una partícula neutra oculta, n. Si n pesa por su cuenta, el neutrino sale miles de veces pesado. Si n solo pesa cuando se rompe la fuerza derecha, pasa esto:

    unión del derecho con n:   proporcional a v
    masa propia de n:          proporcional a v²
    neutrino ligero:           v² ÷ (v · v)  →  v desaparece

*Aquí v es M_R dividida por la masa de la cuerda.* La masa ya no depende de M_R. Solo queda la masa del top, la de la cuerda y unos factores de la cuerda.

**Paso 3. La regla, en cargas.** Los campos encendidos dejan una carga con tres valores: 0, 1 y 2. Para que n no pueda pesar sola:

1. el campo que rompe la fuerza derecha debe llevar carga distinta de 0;
2. n debe llevar la carga contraria;
3. tiene que haber más n de esa carga que de la otra. Así sobran.

Y deben sobrar para las tres familias, no solo para el top.

**Paso 4. Filtrar antes de calcular.** He partido de los 89 conjuntos de 9:0 que build-point20 ya tenía guardados con masas permitidas y fuerzas posibles:

| Condición, en orden | Quedan |
|---|---:|
| nueve masas permitidas | 89 |
| sobra un n para el top | 55 |
| sobran para las tres familias | 33 |
| los tres d ligeros son los de verdad, no sus primos | **6** |

Los 6 son el mismo conjunto visto de tres maneras, con dos o tres campos que rompen. *Por azar esperaría 7: la cuerda no hace nada especial, pero tiene la solución.* En ese conjunto sobran **9 neutros, tres por familia**, y hay tres quarks nuevos.

**Paso 5. Exigir que no cueste energía.** De los 37 campos hay que apagar 7. Quedan 30. Con ellos, D y F son cero, también con S y con los dos campos que rompen.

**Paso 6. Lo que sale en N30.** Con x = 0,8:

| | N30 | Medido o necesario |
|---|---:|---:|
| fallo de las fuerzas, S de 0,03 a 0,3 | 0,10 a 0,02 | menos de 0,5 |
| neutrino mayor, eV | 0,03 a 0,07 | 0,05 o más |
| segundo neutrino, eV | 0,003 a 0,006 | 0,009 o más |
| vida del protón por SU(4), años | 10³⁷ a 10⁴¹ | más de 6 · 10³³ |

*Nadie ha ajustado los neutrinos.* x sí está elegido, y también qué campos se encienden.

**Paso 7. Lo que falla.** Las nueve masas salen todas distintas de cero, pero con la escalera mal. Comparadas con el top, con x = 0,6:

| | Sale | Hace falta a esa energía |
|---|---:|---:|
| charm | 0,2 | 0,0035 |
| up | 0,0007 a 0,001 | 0,000006 |
| bottom | 0,0004 | 0,014 |
| strange | 0,0003 | 0,0003 |
| down | 0,00006 a 0,0002 | 0,000014 |
| tau | 0,0004 | 0,02 |

*El strange sale bien. El charm pesa demasiado y el bottom y el tau, demasiado poco.* Con x = 0,4 el charm mejora, a 0,04, pero el bottom empeora.

**Paso 8. Qué decisión permite tomar.** Trabajar desde ahora en N30 y no en D20. La primera pregunta es si su campo con color de masa negativa se cura. Si no se cura, el color se rompe y el punto cae.

## 1. Correcciones a la sección A

- **A1 pedía un n para el top. Hacen falta para las tres familias** si el Higgs toca a las tres: un νᶜ sin pareja, con un choque de 0,1 a 0,001, ya da más de 1 eV. En un punto de 33 campos (N33) el Higgs 246 da las nueve masas, pero solo protege una familia: neutrino de 10⁸ eV. `numerical`
- **A3, la suma de cargas**, tomada de build-point20: faltaban los dos ochos (1,1,2;8̄), que sienten SU(2)_R y SU(8). La cuenta «los n protegidos son 0, 3, 6…» vale cuando la suma común A es 0. *Se ve:* con tres quarks nuevos sobran −9, 0 o 9; con cuatro o cinco salen 1, 3, 4, 5, 7 o 12. `numerical`
- **El protón.** Como dice ahora build-point20, las nueve masas no bastan para salvarlo. Hay que mirar si el d ligero lleva parte de (6,1,1). En N30 esa parte es 0,0 en el lado derecho y 2 · 10⁻⁶ o menos en el izquierdo. `numerical`
- **Faltaba F = 0.** Está en el apartado 4.
- A3 avisaba del cambio de d por su primo. *Es lo que más corta: de 33 a 6.*

## 2. La regla en los casos ya calculados

`build_nine.py old`; 18 puntos de build-nu20 (6 de 9:0 y 12 de 10:0). Llamo bueno a un neutrino mayor por debajo de 100 eV.

| | Puntos | Resultado |
|---|---:|---|
| dice no, y era malo | 10 | acierto |
| dice sí, y era bueno | 4 | acierto: 28 y 54 de 9:0; 46 y 48 de 10:0 |
| dice sí, y era malo | 4 | **fallo**: 50 de 9:0; 46, 43 y 40 de 10:0 |
| dice no, y era bueno | 0 | |

**14 de 18, y ningún punto bueno rechazado.** *La regla es necesaria, no suficiente.* La usé como filtro y calculé los neutrinos después. Tampoco acierta en dos puntos nuevos con una pareja de u de más (c5_12 y c4_3_2). En N32 y N30, con las tres νᶜ en una sola clase, acierta. `numerical`

## 3. El filtro

`build_nine.py count`. No hay lista nueva: son los conjuntos de build-point20, que salen de las 29524 reglas de orden tres de 9:0.

| Condición | Primer cálculo de fuerzas menor que 1 | Lista completa |
|---|---:|---:|
| conjuntos | 89 | 2623 |
| 1. nueve masas con un Higgs que da top | 89 | 2558 |
| 2. pareja para el νᶜ del top | 55 | 1223 |
| 3. para las tres familias | 33 | 260 |
| 4. los d ligeros son de Fᶜ | 6 | 233 |

- **En la lista completa quedan 233, pero 227 tienen un primer fallo de 3,3 o más.** Los otros 6 son los nuestros, con 0,35. *El choque está entre las fuerzas y todo lo demás, no entre los neutrinos y las masas.*
- *Azar.* En los 89, la condición 4 sola la pasan 18 de 89. Si 3 y 4 fueran independientes quedarían 33 · 18 ÷ 89 = 6,7. Quedan 6.
- El punto limpio de 35 campos de build-pot20 falla en la 1 y en la 2. Solo un up pesa sin v, y su neutrino mayor sale de 9 · 10⁴ a 10⁹ eV. `numerical`, ya en build-nu20 §5.

## 4. De 37 a 30 campos: D = F = 0

Potencial de build-pot20. Dentro del conjunto hay cinco productos de tres campos: (52, 462, 485), (486, 557, 673), (486, 609, 696), (626, 642, 656) y (631, 637, 656).

| Apagados | Campos | D = F = 0 | Fallo, x = 0,6, sin S |
|---|---:|---|---:|
| ninguno | 37 | no | 0,56 |
| 462, 485, 486, 656 | 33 | sí | 1,15 |
| además 557 (**N32**) | 32 | sí | 1,15 |
| 462, 485, 486, 626, 631, 637, 642 (**N30**) | **30** | **sí** | 1,12 |

- En N30, V ÷ g² = 3 · 10⁻¹⁷ en seis de seis búsquedas, con los 30 encendidos. Rompe 22 de 22 cargas; quedan 64 raíces, las nuestras y las de SU(8). `numerical`, doble precisión.
- **Con S y los dos que rompen encendidos:** V ÷ g² de 10⁻¹⁷ a 9 · 10⁻¹⁶ en seis de seis, con S de 0,08 a 0,16. *Hay que recolocar los demás valores; S no es gratis si los otros no se mueven.*
- Los valores no son iguales: φ va de 0,05 a 0,35 cuando la suma de cuadrados es 1.
- **La diferencia entre N30 y N32 es SU(8).** En N30 los cuatro antiochos pesan S · x. En N32 no pesan a nivel árbol. Por eso S arregla las fuerzas en N30 y no en N32 (1,2 a 1,7).

## 5. N30

**Encendidos:** 12, 20, 21, 25, 38, 46, 47, 51, 52, 439, 539, 550, 551, 557, 562, 564, 568, 579, 580, 582, 595, 608, 609, 610, 649, 656, 659, 673, 679, 696. **Rompen:** 11 y 451. **S:** 61, 64, 72, 81. **Higgs:** 170 o 196, los dos con carga 0 y top a primer orden. **Familias:** las tres Q en una clase y los tres u en otra.

**Fuerzas** (`numerical`, un lazo; error de varias décimas):

| x | sin S | S = 0,03 | S = 0,3 | M_R, GeV, con S |
|---:|---:|---:|---:|---:|
| 0,4 | 2,23 | 0,72 | 0,06 | 5 a 6 · 10¹² |
| 0,6 | 1,12 | 0,11 | 0,04 | 4 a 9 · 10¹² |
| 0,8 | 0,39 | 0,10 | 0,02 | 4 · 10¹² a 10¹³ |

*Las fuerzas piden S encendido.* Con S = 0,3, el tamaño natural de build-nu20, cierran en las tres x. Con S = 0 solo cierran cerca de x = 0,8 a 1.

**Neutrinos** (medianas; eV; `numerical` con números de orden uno al azar):

| x | Juegos | Higgs 170 | Higgs 196 | Mezcla |
|---:|---:|---|---|---|
| 0,4 | 6 | 0,01; 8 · 10⁻⁶ | 0,01; 10⁻⁵ | 0,01; 2 · 10⁻⁵ |
| 0,6 | 6 | 0,02; 6 · 10⁻⁴ | 0,02; 3 · 10⁻⁴ | 0,02; 3 · 10⁻⁴ |
| 0,7 | 12 | 0,02; 0,003 | 0,02; 0,002 | 0,02; 0,002 |
| 0,8 | 6 | 0,07; 0,006 | 0,05; 0,005 | 0,03; 0,002 |
| 0,8 | 12 | 0,04; 0,004 | 0,03; 0,003 | 0,02; 0,002 |

- El tercero sale de 10⁻¹⁰ a 10⁻⁷ eV.
- **Pasa el examen fijado en build-nu20 A3** (fallo menor que 0,5; mayor entre 0,01 y 0,25; segundo entre 0,0009 y 0,09) con x = 0,7 y 0,8, para los tres Higgs. Con x = 0,6 falla el segundo neutrino. Es un examen de tamaños, con un factor 5 a 10 de manga.
- En N32, con M_R = 2 · 10¹² y 2 · 10¹³ sale lo mismo: la masa no depende de M_R. Sus valores con x = 0,6 son 0,04 y 0,002 eV.
- Están calculados con S = 0,03. Ninguna pareja de neutros de N30 necesita S⁴ para pesar, así que S no debería moverlos. *No lo he repetido con otro S.*

**Nueve masas** sobre 174 GeV, antes de bajar la energía (`numerical`, mediana de cuatro juegos; Higgs 170):

| x | up | down | leptones |
|---:|---|---|---|
| 0,4 | 0,9; 0,04; 3e-4 | 5e-5; 3e-5; 4e-6 | 5e-5; 4e-5; 7e-6 |
| 0,6 | 1; 0,2; 7e-4 | 4e-4; 3e-4; 6e-5 | 4e-4; 3e-4; 6e-5 |
| 0,8 | 1; 0,6; 1e-3 | 2e-3; 1e-3; 2e-4 | 2e-3; 1e-3; 2e-4 |
| *medido, a M_R (build-point20)* | *1; 3,5e-3; 6e-6* | *1,4e-2; 2,8e-4; 1,4e-5* | *2e-2; 1,2e-3; 5,6e-6* |

En potencias de x: el charm baja como x⁴ entre 0,4 y 0,6, y el bottom como x⁵ por un lazo. *Tiran de x en sentidos opuestos.* Además bottom y tau salen iguales (0,99), V_tb = 0,7 (0,3 a 0,9) y V_us = 0,7: los datos piden casi 1 y 0,22.

**Quarks nuevos.** Tres tipo d. Con x = 0,8 y S de 0,03 a 0,3 pesan de 3 · 10⁴ a 2 · 10⁵ GeV en el ajuste, y de 2000 a 3 · 10⁵ con números al azar. Viven menos de 10⁻¹⁵ s. El siguiente pesa 6 · 10¹⁴ GeV. `heuristic` las vidas.

**Protón** por SU(4): 2 · 10³⁷ a 6 · 10⁴¹ años en cuatro juegos. `heuristic`

## 6. Los campos con color

Masa al cuadrado de un lazo en el punto vacío (build-loop20), en g² M_s²:

- **El (6,1,1) de −0,0057 (campo 694) está curado en N30.** Tiene una masa a nivel árbol con tres campos grandes: M · x³. Su cuadrado es 0,26 M² con x = 0,8 y 0,05 con 0,6, muy por encima de 0,002. Con x = 0,4 queda 0,004: justo. `numerical` el producto, `heuristic` su número.
- **Peligro nuevo: el (4,2,1) número 99, con −0,019.** Lleva color y no encuentra pareja por carga, así que ningún choque le da masa. Otro, el (4̄,2,1) 669, con −0,020, tiene pareja por carga pero no a nivel árbol con cuatro campos o menos. *Si nada más los empuja, rompen el color.* Falta su masa con los 30 campos encendidos, que cambia en una cantidad parecida. Un término D pequeño también la cambia. `numerical` los signos, `heuristic` la conclusión.
- La media de μ de los 30 es positiva, +0,015: *N30 no se sostiene solo a un lazo*, como los puntos de build-pot20. x sigue elegido.

## 7. Elegido y reproducido

- **Elegido:** la cuerda 9:0, los 30 campos, los dos que rompen, x, S, y 170 o 196 como Higgs ligero.
- **Calculado:** M_R, las clases de carga, los tres quarks nuevos y los nueve n de más.
- **Reproducido:** las tres fuerzas juntas, un top, los dos neutrinos en tamaño, el strange y la vida del protón.
- **No reproducido:** charm, up, bottom, tau, y las mezclas.

## 8. Límites

- Números de orden uno al azar. Las medianas cambian en un factor 2 entre 6 y 12 juegos.
- Un x común para todos, aunque los valores cambian hasta 7 veces. *Hay que repetir con los valores de verdad.* Es lo que más puede mover las masas.
- El lazo es un factor fijo, 0,0023. Fuerzas a un lazo, sin umbrales de la cuerda.
- No se ha visto por qué 170 o 196 queda ligero y los otros no.
- La regla del neutrino falla en 4 de 18 casos y no sé qué los distingue.
- Solo reglas de orden tres y un cero de D y F por variante.
- No se ha comprobado que los valores de N30 con S den el mismo S para los cuatro antiochos.
- Frase de la lista de 32 que rompe: la supersimetría en el espacio-tiempo.
- No se ha ejecutado ninguna prueba general ni Lean.

## 9. Títulos propuestos para el registro

- **R18281** (`symbolic`): un neutrino ligero independiente de M_R pide que los campos que rompen SU(4) lleven carga de orden tres y que sobren neutros de la carga contraria.
- **R18282** (`numerical`): esa regla acierta en 14 de 18 puntos ya calculados y no rechaza ninguno bueno.
- **R18283** (`numerical`): de 89 conjuntos de 9:0 con nueve masas y fuerzas posibles, 6 protegen las tres νᶜ y conservan los d de Fᶜ; son un conjunto en tres copias, con dos o tres campos que rompen.
- **R18284** (`numerical`): N30 cumple D = F = 0 con 30 campos, también con S y los dos que rompen.
- **R18285** (`numerical`): en N30 las fuerzas cierran con fallo 0,02 a 0,11 para x = 0,6 y 0,8 y S de 0,03 a 0,3.
- **R18286** (`numerical`): en N30, con x = 0,8, los dos neutrinos mayores salen en 0,02 a 0,07 y 0,002 a 0,006 eV, sin ajustar.
- **R18287** (`numerical`): N30 da nueve masas sin pagar v, con el charm 50 a 170 veces pesado y el bottom 7 a 35 veces ligero para x = 0,6 a 0,8.
- **R18288** (`heuristic`): en N30 el protón vive 10³⁷ años o más por SU(4).
- **R18289** (`numerical`): en N30 el (4,2,1) número 99 tiene masa al cuadrado negativa en el punto vacío y ninguna pareja por carga.

**Líneas para el mapa.** 9:0, N30 · base nueva · fuerzas, neutrinos y protón a la vez; falla la escalera de masas y un campo con color queda por curar. 9:0, punto de 35 campos · apartado · neutrino de más de 9 · 10⁴ eV. 9:0, N32 · en reserva · neutrinos buenos, fuerzas 1,2.

## 10. Siguiente paso exacto

La masa de un lazo del campo 99 con los 30 de N30 encendidos, con el cálculo de build-phi4. Es un número, y decide si N30 vive. Si es positiva, repetir las nueve masas con los valores de verdad de los 30 campos en lugar de un x común: φ cambia hasta 7 veces, y ahí puede estar la escalera que falta entre charm y bottom.

## A. A mano: el neutrino como una carga

Notación de build-point20. q es la carga de orden tres que dejan los campos grandes; ellos llevan q = 0. F lleva Q y L. Fᶜ lleva u, d, e y νᶜ. φ es un campo que rompe SU(4) y la fuerza derecha, del tipo (4,1,2), con valor v = M_R/M. φ' es su pareja (4̄,1,2). n es un fermión neutro oculto.

### A1. Qué carga necesita n

Tres choques deciden la masa del neutrino del top:

    Dirac:    ν · νᶜ · H          tamaño del top
    unión:    νᶜ · n · φ          M · v · a
    propia:   n · n · (algo)      M · b

La masa ligera es m = m_top² · (M b) ÷ (M v a)² . *Si b no lleva v, m crece como 1/M_R²: es el caso malo.* Hace falta b = b' · v². Entonces v se cancela:

    m = (m_top² ÷ M) · b' ÷ a²,   con m_top² ÷ M = 3 · 10⁻⁵ eV

Con cargas:

1. El top pide q(F) + q(Fᶜ) + q(H) = 0, y A2 de build-point20 pide q(H) = 0. Luego q(ν) = − q(νᶜ).
2. **q(νᶜ del top) = 0**, o ν tiene otra familia de carga opuesta. Si q(ν) no es 0 y está solo, ν · ν está prohibido a todo orden: neutrino sin masa.
3. La unión pide q(n) = − q(φ).
4. Que n no pese solo pide q(n) distinta de 0. **Luego q(φ) es distinta de 0: la carga de orden tres la tienen que romper los mismos campos que rompen SU(4).**
5. n · n · φ · φ' pide q(φ') = q(φ). Si fuera q(φ') = − q(φ), el primer choque es n · n · φ'⁴, con v⁴. Sale m = m_top² v² ÷ M, menos de 10⁻¹² eV: demasiado ligero.
6. Otros neutros n' con carga + q(φ) se casan con n. **Hace falta que sobren: N(−q_φ) − N(+q_φ) ≥ 1**, y 3 para que las tres familias vayan así.

`symbolic` los puntos 1 a 6, con las reglas de build-point20. Las etiquetas derechas entran igual que una carga: son parte de la misma suma.

### A2. Qué manos y qué órdenes

Las cargas dicen qué está prohibido siempre. El árbol pide además campos de una sola mano. Con e = 0,0023 por lazo y sin contar x:

| Unión νᶜ n φ | Propia n n φ φ' | m del neutrino mayor |
|---|---|---:|
| árbol | árbol | 3 · 10⁻⁵ eV |
| un lazo | un lazo | 0,013 eV |
| un lazo | árbol | 5 eV |
| árbol | un lazo | 7 · 10⁻⁸ eV |

*Cada campo grande de más en la unión multiplica m por 1/x².* Con las dos a nivel árbol hacen falta 1/x^(2a−b) = 1700: por ejemplo x = 0,3 con tres campos en la unión y ninguno en la propia, que da 0,04 eV. Por eso la fila 1 también vale. `heuristic`

Regla para filtrar: *pasa un punto si q(νᶜ del top) = 0, hay un φ encendido con q distinta de 0, sobra algún n de carga − q(φ), y φ, φ' permiten n n con dos campos que rompen.* Lo que da masa propia a n solo por un lazo cuenta como «casi protegido».

### A3. Con las condiciones de build-point20: ¿chocan?

- (a) pide q = 0 en el Higgs y familias opuestas dos a dos. No choca: φ no entra en las masas de quarks a primer orden.
- **Aquí sí puede chocar.** Con q(Fᶜ) = 0, un quark S6 de carga − q(φ) se une al d de Fᶜ con el mismo φ: *es el mismo choque que el de n.* Entonces el d ligero pasa a ser el de S6. Si sobra algún S6 de esa carga, la parte 3 de (a) cae. **Hace falta que sobren n y no sobren S6 con la misma carga.**
- Lo mismo con L: un H sin pareja de carga − q(φ), o de − q(φ'), se come una L.
- Familias (0,0,0): los tres νᶜ sirven. Familias (0,1,2): las de carga 1 y 2 se dan masa una a la otra, y salen *dos neutrinos de la misma masa* más uno suelto, sin mezcla mientras q sea exacta.
- **Regla de suma con la gravedad.** La suma de cargas de todos los fermiones, contados uno a uno, tiene que ser 0 módulo 3, porque en una cuerda vale 24 veces la de una fuerza. F y Fᶜ se cancelan, S6 aporta 6q = 0, y H sin pareja aporta 4q = q. Con los demás grupos ocultos vacíos y A = 0:

      el número de n protegidos es 0, 3, 6…

  *Serían tantos neutros protegidos como familias, o ninguno.* `heuristic`: hipótesis de anomalía universal y de que la materia oculta no aporta; se mira en la cuenta.

### A4. El segundo neutrino

Con νᶜ de tres familias en el caso bueno, m₂ ÷ m₃ = (y₂ ÷ a₂)² (a₃ ÷ y₃)², con y los choques con el Higgs. Los datos piden 0,17 o más, así que a₂ tiene que ser pequeño en la misma proporción que y₂ (hasta un factor 2,4). *Eso lo cumple un φ cuya unión con la segunda familia lleva tantos campos grandes como su masa de quark.* No es una carga: es una cuenta de potencias.

### A5. Qué espero de los casos ya calculados

En los puntos con «pareja protegida» (28 y 54 de 9:0; 46 y 48 de 10:0) la regla debe decir sí. En los demás debe decir no. Se cuenta abajo cuántos acierta.
