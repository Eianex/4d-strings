# build-threeplanes: tres familias, tres planos, sin gemelos

*Entrega en curso. La parte A está escrita y subida antes de contar cuerdas.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18511 a R18519 y R18560 a R18579, solo propuestas. Un autor, sin lector; nivel árbol.

## A. A mano, antes de contar

**A1. (7,2,3)/6, tres ángulos distintos: k = 3.** La condición de V es la misma lista: la vuelta de más sube el cuadrado en 48/36 y 6 × 4/3 = 8 es par. h² = (1,2,0)/3 deja quieto el plano 3. Las partículas normales viven en los cajones 0, 2 y 4, que son la cuerda de h². Con un plano quieto, cada zurdo tiene su diestro: N = 0, y Q + u = 0. **Cerrado.** `symbolic`

**A2. k = 2.** Las partículas normales viven en los cajones 0 y 3, o sea, en la cuerda de h³. Para (7,1,2)/6 y para (7,2,3)/6, h³ es media vuelta en dos planos y deja quieto el otro.

1. Con un plano quieto, cada diez zurdo de fase φ bajo h viene con un diez diestro de fase φ + θ, donde θ es la vuelta del plano quieto: 1/3 o 2/3. Las fases de un diez que h³ deja pasar son tres: φ, φ + 1/3 y φ + 2/3.
2. Q, u y e de un mismo diez difieren en V · x = 1/3. Cada uno toma una de las tres fases.
3. Sea cⱼ el número de dieces con fase j/3. Los netos de Q, u y e son c₀ − c₁, c₁ − c₂ y c₂ − c₀. Suman cero.

*Q + u + e = 0: tres familias iguales son imposibles con k = 2, con cualquier ángulo.* **Cerrado.** `symbolic`; en el cajón 0, comprobado en todos los V de un bloque E6 o E8

**A3. k = 1.** Solo el cajón 0. En todos los V de orden seis de un bloque E6 o E8, Q, u, d, L y e nunca salen iguales. **Cerrado** para un bloque a nivel uno. `numerical`, lista cerrada (`build_threeplanes.py box0`)

**A4. El producto de primer orden.** En el cajón 0 pide un campo de cada plano: Q del i, u del j, Higgs del k. Une familias *distintas*. Si Q₁ u₂ y Q₂ u₁ usan el mismo Higgs, salen dos quarks iguales, aunque los ángulos sean distintos. Para que haya uno solo, Q₁ y Q₂ deben llevar *cargas distintas*; entonces sus Higgs son distintos. Dos planos con ángulos distintos lo consiguen solos: un mismo p no puede cumplir p · V = φ₁ y p · V = φ₂.

**A5. ¿Media vuelta que separe los gemelos?** No existe en esta red. La red derecha es E6. He mirado los 51 840 giros de su grupo; 72 conmutan con h. Ninguno es (0,1,1)/2 ni (1,0,1)/2. `numerical`, lista cerrada (`centre`)

Los que tratan distinto los planos 1 y 2 son de tercio de vuelta, y esos rompen también la supersimetría de h², o de *cuarto de vuelta*: (1/4, 3/4, 0). Este la conserva.

**A6. La salida: la raíz cuadrada de h.** Un cuarto de vuelta (1/4, 3/4, 0) por un tercio de vuelta en los tres planos da

    t = (1, 7, 4)/12 : tres ángulos distintos.

Es el giro de orden doce de la red E6, el de Coxeter. t² = (1,1,2)/6 salvo vueltas enteras: *el giro de siempre, con supercompañeras*. Otra vez una sola operación, t, con una vuelta entera de más que quita las supercompañeras. Mi enunciado de los planos gemelos pedía orden seis. Con orden doce no vale.

**A7. Ley de cargas.** V · x = 1/2, y cajones a = 0…11. Q + color/3 = a/2 (mod 1). Las normales están en los cajones pares, que son la cuerda de t², quiral. Q + u = N de t², y hacen falta N = 6. Condición de V: 12 V en la red y 6 V² entero.

**A8. El cajón 0 con tres condiciones.** Un fermión zurdo del plano i pide p · V = θᵢ + 1/2: 7/12, 1/12 y 10/12. Sea q la fase del Q de un diez; su u y su e tienen q + 1/2. Hay cuatro clases de dieces útiles:

| diez | q | da |
|---|---|---|
| A | 7/12 | Q en el plano 1; u, e en el 2 |
| B | 1/12 | Q en el plano 2; u, e en el 1 |
| C | 10/12 | Q en el plano 3 |
| D | 4/12 | u, e en el plano 3 |

Los cuatro a la vez dan un Q, un u y un e por plano, y con *cargas distintas*.

**A9. ¿Un top o dos?** Un producto une dos dieces distintos y planos distintos. Quedan cuatro: Q₁u₃H₂ (A, D), Q₂u₃H₁ (B, D), Q₃u₂H₁ (C, A) y Q₃u₁H₂ (C, B). Cada uno lleva *su propio Higgs*: **un solo quark pesado por Higgs.** Q₁u₂ no está: los dos son del diez A. *Espero:* si el Higgs ligero es uno, un top; las otras dos familias, sin masa a primer orden. `symbolic`

**A10. Qué la mata.** (a) E6 solo tiene tres dieces: los cuatro a la vez piden un bloque E8; (b) taquión en los cajones 1, 5, 7 u 11; (c) que N de t² nunca sea 6 con el candado.
