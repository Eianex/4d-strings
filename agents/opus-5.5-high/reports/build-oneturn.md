# build-oneturn: una sola operación que gira los planos y lee las cargas

*Entrega en curso. La parte A está escrita a mano y subida antes de contar nada.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18500 a R18519, solo propuestas. Un autor, sin lector; nivel árbol.

## A. A mano, antes de contar

**Qué es.** Un solo elemento de orden seis, h. A la derecha gira los planos (7,1,2)/6: es (1,1,2)/6 con una vuelta entera de más en un plano. Una vuelta entera no mueve un bosón y cambia el signo de un fermión. A la izquierda desplaza V. Solo hay seis cajones, a = 0…5, el número de veces que la cuerda da h al cerrarse.

**A1. La condición de V.** La vuelta de más es la flecha f = (1,0,0,0), y v · f = 0. El cuadrado del giro sube en 1, y 6 × 1 ÷ 2 = 3 es entero. *La condición de V es la misma que sin la vuelta:* la lista de desplazamientos de orden seis que ya teníamos sirve entera. `symbolic`

**A2. Cubo y cuadrado.** h² es un giro de orden tres sin signo, y conserva una supersimetría. h³ es media vuelta con signo, y la quita.

- Cajones pares: nacen de una cuerda con supercompañeras, la de h², y h³ deja pasar de cada pareja *o* el bosón *o* el fermión.
- Las fuerzas que quedan no tienen gauginos. Los fermiones del cajón 0 con carga de fuerza son de las fuerzas perdidas.

**A3. La ley de cargas.** Sea x la raíz perdida que unía color y fuerza débil, con V · x = k ÷ 6. En el cajón a,

    Q + color/3 = a · k/6      (mod 1)

La fracción de carga es el número del cajón. Como h también gira los planos a veces:

- k = 1: fracción de carga = *fracción de vuelta del plano 1* que dan los planos al recorrer la cuerda;
- k = 2: fracción de carga = fracción de vuelta del plano 3;
- k = 3: fracción de carga = tres veces la del plano 1.

*Esta es la frase que une planos y cargas.* Vale para todo estado, y no se pone a mano: sale de que hay un solo generador. Lo que sí se elige es k. `symbolic`

**A4. ¿Atado?** Hace falta una raíz oculta y con V · (x + y) entero, en el centro de fuerzas que queden. k = 3: E7 cortada a SU(8). k = 2: E6 a SU(3)³, o E8 a SU(9). k = 1: E8 a SU(6) × SU(3) × SU(2), las tres juntas (build-onelaw). Si se cumple, ninguna fracción queda suelta.

**A5. De dónde salen las familias.** Una partícula normal tiene Q + color/3 entero, así que a · k es múltiplo de 6:

| k | cajones con partículas normales |
|---|---|
| 1 | solo 0 |
| 2 | 0 y 3 |
| 3 | 0, 2 y 4 |

Con k = 3, h² deja SU(5) entera, y h³ corta cada diez: pasa Q, o pasan u y e. Para tres familias la cuerda de h² necesita *seis* dieces netos.

**A6. ¿Qué plano, qué partícula?** En el cajón 0, un escalar del plano i cumple p · V = φᵢ (1/6, 1/6, 2/6), y un fermión, φᵢ + 1/2. Dentro de un mismo diez o cinco de SU(5), las partes difieren en V · x. Con k = 3: *lo que siente la fuerza débil y lo que no la siente están en planos de distinta clase* (1 y 2, o 3). La regla separa débil de no débil. No separa quark de leptón: para eso h tendría que cortar también SU(4).

**A7. Los escalares malos.** Están en los cajones impares, con k = 3 justo los de media carga. Con un solo generador esos cajones siguen ahí. *Espero que aparezcan en casi todas.* Es otra operación, no otro sitio.

**A8. Qué la mata, dicho antes.** (a) taquión en los cajones 1 o 5; (b) seis dieces que no se reparten tres y tres; (c) candado: la misma V debe cortar las dos raíces a la vez; (d) ningún (4,1,2) para romper la fuerza derecha.
