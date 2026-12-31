# build-m65three: M65 con la fuerza oculta SU(3) en los vacíos nuevos

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. *Trabajo en curso: esta sección se ha escrito y subido antes de mirar ningún vacío.*

## A. El margen, escrito antes

Dos copias a la vista, fuerza oculta SU(3), factor de delante puesto a 1. La rebaja es la raíz cúbica de (producto de las masas de los tripletes ocultos) ÷ (producto de los bosones pesados al cuadrado). *(heuristic el freno, numerical el resto)*

| Gravitino = supercompañeros | SU(3) pide sin rebaja | con 0,1 | con 0,01 | con 0,001 | con 10⁻⁴ | 1/α sin parejas de más |
|---|---:|---:|---:|---:|---:|---:|
| 4 × 10⁷ GeV | 22,9 | 20,8 | 18,7 | 16,6 | 14,5 | 25,5 a 25,9 |
| 10⁸ GeV | 22,0 | 19,9 | 17,8 | 15,8 | 13,7 | 25,8 a 26,3 |
| 3 × 10⁸ GeV | 21,0 | 18,9 | 16,8 | 14,8 | 12,7 | 26,2 a 26,7 |
| 10⁹ GeV | 19,9 | 17,8 | 15,8 | 13,7 | 11,6 | 26,6 a 27,2 |

**Pasa un vacío que cumpla, tal como sale y sin mover nada:**

1. *Fuerzas:* las tres a 1 unidad de 1/α entre la mayor y la menor.
2. *Supercompañeros:* gravitino y supercompañeros con la misma masa, entre 4 × 10⁷ y 10⁹ GeV. Es lo que piden el top y el Higgs. El factor de delante desconocido (entre 1/3 y 3) vale ±1,0 en 1/α; en la masa común, a rebaja fija, es menos de un factor 3.
3. *Freno:* sale de la rebaja del propio vacío. Con 10⁻⁴ o menos en los vacíos típicos, M65 se cierra.
4. *Fuerzas de más:* ninguna, contando todas las raíces, y ninguna U(1).
5. *Materia oculta:* todos los tripletes por encima de la escala de su fuerza, unas 3 × 10⁻⁴ a 9 × 10⁻⁴ de la cuerda.
6. *Limpieza:* valores hasta 0,5; ninguna unión por debajo de 0,05; ninguna pareja cuya masa salga 100 veces menor que el mayor de los términos que la forman.
7. *F = 0* con los productos de tres, seis y nueve campos, o lo que falte medido.

**Qué se cuenta.** La fracción de vacíos que pasa cada condición y las dos distribuciones enteras, separación y gravitino. *No* el mejor punto.

## B. Primera tanda, con acoplos sorteados (guardada, no se amplía)

Los productos de seis y nueve campos van *sorteados*. Los de tres, sorteados al principio y exactos después (`build-m65coef`).

- **La energía completa.** Los productos permitidos se construyen con invariantes de todas las fuerzas de la cuerda. En la SU(3), 50 campos encendidos, hay 28 productos de tres, 647 + 865 de seis y 28471 de nueve. Está todo lo que las cargas permiten para las masas. *(numerical)*
- **Corrección a [build-m65two](build-m65two.md).** Allí los productos de seis eran solo productos de dos cúbicos. Faltaba la traza única (A B C A' B' C').
- **Tamaño por número de campos**, con valores de hasta 0,5: cada escalón de tres campos baja F entre 3 y 10 veces. Los de doce empujan 0,002 o menos.
- **Los vacíos no tienen todo encendido.** Quedan de 24 a 38 campos de 50, y siempre alguna pareja oculta casi sin masa: rebaja de 10⁻¹³ o menor. Ninguno pasa.
