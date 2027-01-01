# build-noswap: orden doce sin espejo entre color y débil

*Entrega en curso. La parte A está escrita a mano y subida antes de contar.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18632 a R18639 y R18670 a R18679, solo propuestas. Un autor, sin lector.

## A. A mano, antes de contar

**A1. Qué potencias pueden cambiar color por débil.** t^m hace el mismo grupo si m = 5, 7 u 11.

- *t¹¹* es t al revés: conjugación de carga. Lleva cada fuerza a sí misma. Nunca cambia color por débil.
- *t⁵* es t⁷ por la conjugación, porque 5 = −7 (mod 12).
- Queda **t⁷**. Cambia los planos 1 y 2.

**A2. Qué es 7V.** 7V = V + 6V. Las raíces de altura par no lo notan: 6 por un par es múltiplo de 12. Las de altura impar cambian de signo. Las fuerzas de la madre t² son las raíces de altura 0 y 6, todas pares. Por tanto t⁶ conmuta con todas ellas: es un elemento z del *centro* de las fuerzas de la madre, con z² = 1.

El espejo existe si hay un giro de la red que lleve t a z · t. Ese giro fija t², así que es un giro de las fuerzas de la madre. `symbolic`

**A3. La condición.** Color y débil están unidos por x, con V · x = ½, es decir, altura 6. Luego están dentro de *una misma fuerza simple F de la madre*. t la parte en dos. Un giro de F no puede mandar el color a la débil si los dos trozos no son iguales. Casos:

| F en la madre | lo que deja t | ¿espejo entre color y débil? |
|---|---|---|
| SU(5) | SU(3) × SU(2) | no: el centro de SU(5) es de orden 5, no hay z |
| SU(6) | SU(3) × SU(3) | **sí**, si z = −1: el giro cambia las dos mitades |
| SU(6) | SU(4) × SU(2) | no: distinto tamaño |
| SU(p + q), p ≠ q | SU(p) × SU(q) | no |
| SU(8) | SU(4) × SU(4) | posible |
| SO(10) | SU(4) × SU(2) × SU(2) | no |
| E6, E7, E8 | trozos distintos | no, salvo que los dos trozos sean iguales |

**Enunciado.** *Un sitio se libra del espejo por sí solo si la fuerza que contiene el color y la que contiene la débil son de distinto tipo.* En particular, SU(3) de color con SU(2) débil se libra siempre. La 73 y la 112 tienen espejo porque su débil está dentro de una SU(3) igual a la del color. `symbolic`

**A4. Lo que librarse no da.** Quita el empate exacto. No dice quién va primero: eso lo deciden las masas.

**A5. Condiciones de paso, escritas antes de mirar masas.** Con las masas exactas de todos los escalares, sea N el grupo neutro más bajo hallado (carga cero, sin dos miembros unidos por una fuerza ni por un producto de tres) y X el más bajo hallado que lleve al menos un quinto de su peso en campos con color, carga eléctrica o fuerza débil. Error: 0,003.

- *neutro primero* (pasa): N < 0 y N < X − 0,003;
- *sin decidir*: N y X a menos de 0,003;
- *Higgs, color o electricidad primero*: X < N − 0,003, con el nombre de lo que lleve X.

Cuento también cuántas cuerdas he mirado y con qué herramienta.

## A bis. Dos correcciones, escritas antes de las masas exactas

**B1. Un espejo no mata por sí solo.** En build-exact73 dije que el empate entre el Higgs y su gemelo con color descarta el origen. Mal razonado. Si se rompe una de las dos SU(3) y queda la otra, *la que queda es la que llamamos color*: los dos vacíos del empate son el mismo con los nombres cambiados. Lo que descarta el origen de la 73 es otra cosa, que también estaba medida: el primer grupo rompe la SU(2) débil a la escala de la cuerda, y los neutros van detrás. El veredicto sigue; la razón cambia.

**B2. Hay otro espejo: izquierda y derecha.** La tabla de A3 pone SO(10) → SU(4) × SU(2) × SU(2) sin espejo entre color y débil. Es cierto, pero ahí z cambia *las dos SU(2)*: la débil por la derecha. El recuento lo da en 68 sitios.

**B3. Criterio corregido.** La imagen en el espejo del grupo neutro no es un rival: es el mismo vacío. En las cuerdas con espejo, X debe llevar al menos un quinto de su peso en campos cargados para *las dos* lecturas. Todo lo demás de A5 queda igual.
