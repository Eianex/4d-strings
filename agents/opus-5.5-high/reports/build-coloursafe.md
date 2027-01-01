# build-coloursafe: qué mantiene entero el color

*Entrega en curso. La parte A está escrita y subida antes de calcular.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18660 a R18669 y R18650 a R18659, solo propuestas. Un autor, sin lector.

## A. A mano, antes de calcular

Cuerda de dos operaciones sobre el giro V: W parte las fuerzas; s quita las supercompañeras. Sin s habría supersimetría. Llamo G₀ a las fuerzas que quedan con V y W. Unidades: g² M_s² ÷ 48π².

**A1. Las cuatro piezas.** m² = Fuerzas + Productos + Traza + División.

- **Fuerzas** = 2r + 4 − 2g. r: raíces que mueven al escalar y siguen siendo fuerza. g: raíces de G₀ que s convierte en un fermión perdido. Las que quita W no cuentan.
- **Productos** = 2 × (parejas de escalares) − 2 × (parejas de fermiones), de la mitad ordinaria.
- **Traza** = ½ p · Σ p, sumada a los escalares ordinarios.
- **División** = choques con los escalares de la otra mitad − 2 × (parejas de fermiones de esa mitad).

**A2. Lo que da la fuerza sola.** Si W corta X, no hay fermión perdido que una color y fuerza débil: g solo cuenta fuerzas ocultas.

| | r | fuerzas, con g = 0 | una operación (gemelos) |
|---|---:|---:|---:|
| Higgs | 1 | +6 | 0 |
| u, d, triplete | 2 | +8 | 0 o +4 |
| Q | 3 | +10 | +4 |
| neutro | 0 | +4 | |
| si el color está en SU(6): (15) | 8 | +20 | |
| (6, 2) | 6 | +16 | |
| (6) | 5 | +14 | |

*Dos operaciones protegen más el color que una:* de 4 a 8 unidades. Y una fuerza mayor que contiene el color lo protege más aún.

**A3. Regla de suma.** En un producto A·B·C de tres escalares la traza suma cero, porque las cargas suman cero. Las fuerzas suman 6 + 10 + 8 = +24 para H, Q y u, menos 2g. No hay razón para que el total sea cero. Además, las familias son fermiones y s quita *sus* escalares: no tienen gemelo ni supercompañero. El producto del top deja solo al Higgs, con −6 por cada uno. **Entonces aquí sí cabe lo que buscamos:** un top da H = 6 − 6 = 0 antes de traza y división, y Q, u quedan en +10 y +8. La traza empuja a H y a la pareja (Q, u) en sentidos contrarios: ponerla algo negativa para H ayuda a los dos.

**A4. Apuesta para 4:1.** Su color está en SU(6) × SU(2). *Apuesto a que la pieza que lo mantiene positivo es la fuerza*, y que el defecto y la virtud son la misma cosa.

**A5. Por qué 4:1 no puede romper sola su SU(6).** El campo neutro que la rompería es una componente de un multiplete de SU(6) que también tiene componentes con color. En el origen todas pesan lo mismo. *Si todo lo que lleva color es positivo, el que rompe SU(6) también lo es.* A un lazo, «nada con color se enciende» y «SU(6) se rompe a SU(3)» se excluyen, salvo que otro campo que se enciende antes lo arrastre. `symbolic`
