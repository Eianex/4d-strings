# build-line3: la cuerda (6,14,119) con una línea de orden tres

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17895 a R17899 y R17930 a R17939, solo propuestas.

## A. A mano, antes de contar ninguna línea

**1. Qué es una línea aquí.** Es una traslación W, con 3W en la red, que conmuta con el giro θ = (1,1,2)/6. Conmutar pide que (1 − θ) w_der esté en la red E6 de la derecha.

- El determinante de 1 − θ es 1 · 1 · 3 = 3. Los dos primeros planos no dejan ninguna traslación; el tercero deja tres.
- Esas tres son justo las clases de E6*/E6. Sumando un vector de la red, la parte derecha se puede llevar a cero.
- *Toda línea de orden tres equivale a un desplazamiento solo de la izquierda.* Por tanto, la cuerda con línea es la misma operación sobre otra red izquierda. *Symbolic, a mano.*

**2. Condiciones de cierre.** W² en (2/3)Z y 6 V·W entero. Cada línea que cierra admite tres fases relativas entre V y W.

**3. Qué fuerza deja en E6.** Una línea de orden tres se escribe con siete enteros no negativos s, uno por nodo, con pesos (1,1,1,2,2,2,3) y suma 3. Se apagan los nodos con s distinto de cero.

| Suma 3 | Fuerza que queda de E6 | ¿Puede contener solo las nuestras? |
|---|---|---|
| 3 en un nodo de peso 1 | E6 | no |
| 2 + 1 | SO(10) × U(1) | no: sin adjuntos no se rompe hasta las nuestras del modo normal |
| 1 + 1 + 1 | SO(8) × U(1)² | no: color y débil no caben a la vez |
| 1 + 2, mismo brazo | SU(6) × U(1) | no; solo leída con la hipercarga girada |
| 1 + 2, brazos distintos | SU(5) × SU(2) × U(1) | no; igual, o con color dentro de SU(5) |
| 3 en el centro | SU(3)³ | no: queda entera la SU(3) derecha |

Para dejar solo SU(3) × SU(2) y factores U(1) hay que apagar cuatro nodos: 1 + 1 + 1 + 2 = 5 como mínimo. *Con orden tres es imposible.* Con orden seis cabe, pero en esta cuerda el giro no toca E6. Así que la línea sola siempre deja una fuerza de más. Romperla exigirá encender campos neutros de las propias familias. *Symbolic, a mano.*

**4. Qué pasa de cada 27.** Las tres familias son (27, 3) de E6 × SU(3). La línea parte el 27 en tres trozos según su fase. En SU(3)³ son 9 + 9 + 9: quarks, leptones y antiquarks. La SU(3) de familias también se parte, de tres modos:

- Paso 1. Las tres fases iguales: pasa el mismo trozo tres veces.
- Paso 2. Dos iguales y una distinta: pasa un trozo dos veces y otro una.
- Paso 3. Las tres distintas: pasa cada trozo una vez, en total *una familia completa*.

Pasa un tercio en el paso 3. Las otras dos familias tienen que venir de los sectores girados o de los enrollados. En la cuerda sin línea esos sectores suman cero. *Ahora tienen que sumar dos.*

**5. El top.** Los campos sin girar del primer E8 estaban todos en el plano 3. Lo que pasa la línea sigue ahí y no se acopla entre sí. Un top de primer orden necesita al menos un campo de un sector girado o enrollado.

**6. Qué la mata, dicho antes de contar.** Una línea pasa si cumple las cuatro:

- a. Tres familias netas, y nada de color o carga débil sin pareja.
- b. Alguna fuerza oculta con 3C mayor que el índice de su materia, y k × C ≈ 6. Si es SU(6), índice menor que 18.
- c. La fuerza derecha sobrante tiene campos neutros que puedan romperla. Si no los tiene, muere.
- d. Un acoplamiento Q u H de primer orden.

Si ninguna línea cumple a y b juntas, el diseño «una copia, este giro, E6 con tres 27» queda cerrado.
