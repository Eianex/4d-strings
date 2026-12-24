# Z₃ × Z₆ con el desplazamiento extra δ

Tarea `z3xz6-delta`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Identificadores propuestos: R6910 a R6919.

# Definición y reglas, escritas antes de calcular

**Pregunta.** `z3xz6-search` (16c115f4) recorrió la clase sin δ: 150 336 modelos, ocho espectros, el mejor 2790 (2, 0). ¿Hay algo mejor con δ?

## Qué puede ser δ

* δ es una traslación de la red de cargas, solo a la izquierda, que conmuta con θ y φ. Si conmuta con el intercambio, δ ∈ I ⊗ Q, con I la red invariante de rango 14.
  Orden m: mδ ∈ L. Condición de nivel: δ² par (con el representante elegido en su clase).
* **Cociente por δ primero.** Da otra red de Narain con la misma parte derecha E₆: L′ = {x ∈ L, x·δ entero} + Zδ, y otra red invariante I′. Después θ y φ actúan sobre L′ como antes.
  Así, un modelo con δ de **cualquier** orden es una terna (I′, h, s) sin δ, con h y s referidos a I′. (`symbolic`)
* **Torsión discreta.** La de (δ, φ) y (δ, θ) es un carácter de L′ y se absorbe cambiando h o s por un elemento de I′ ⊗ Q; al recorrer todos los h y s de I′ ya está contada.
  Queda solo la de (θ, φ), Z₃, como sin δ. (`symbolic`)
* **Cuántas hay.** `z6i-class` cerró la lista de I′ bajo vecinos de orden 2: 46 redes, 25 con det 768 y 21 con det 192. Dos redes con igual determinante, raíces y número
  de vectores de norma 4 se toman como iguales (hipótesis heredada, `numerical`). `z3xz6-search` hizo dos: la 0 (caso A) y la 7 (caso B).
* **Det 192.** Ahí θ es también un desplazamiento (R6454), y con φ, otro desplazamiento, todo el grupo queda de rango 22 y nivel 1. No hay ningún factor A₂ ni A₁ de nivel 2, así que
  **las 21 redes caen en el filtro 2 sin calcular**. Lo que quedaría abierto son las lecturas con color y débil diagonales, que no son de esta clase de filtros.
* **Quedan 23 redes de det 768.** En cada una hay las mismas 28 · (3²³ + 2 · 3¹¹) parejas (h, s) (se comprueba) y 9 modelos por clase (3 torsiones, 3 elevaciones).
  Estimación por el orden del grupo de Weyl: unos 2,4 millones de clases, de ellas 1,6 millones en la red 21 y 0,5 en la 17.

## Qué estaba hecho con δ

* `z3xz6` hizo una muestra al azar de 9 000 sorteos con δ de orden 2, solo con cargas enteras, y no guardó ningún modelo de tres familias fuera de SU(5).
* `siblings` (837 modelos) y `larger-groups`: ninguna fila guardada tiene δ. **No hay ningún modelo publicado con δ** contra el que validar.

## Qué se recorre

1. Red a red, de menos a más clases estimadas. Una red se llama «completa» solo si se recorren todas sus clases y las órbitas suman el número analítico de parejas.
2. Tope de unas cuatro horas de un proceso para el recorrido. Lo que no quepa se hace por muestra de semilla fija y se llama muestra, con su fracción.
3. Prioridad si hay que elegir: las redes con más clases que tengan factores A₂ y A₁ enteros de nivel 2 por segundo de cálculo.

## Validación, antes del recorrido

* Sin δ: A6 (0, 0), A6 (1, 2) y 2790 (2, 0) con sus contenidos.
* Con δ: la red 0 se obtiene también desde el caso B con δ de orden 3, y la 7 desde el caso A con δ de orden 3. Los modelos A6 y B10 escritos con ese δ, por una isometría explícita,
  tienen que dar la misma huella. Es la prueba de que el índice trata bien δ.
* Green–Schwarz en cada modelo que pase la prueba de color y en uno de cada cien de los demás.

## Filtros

Los de `z3xz6-search`, sin cambios y en el mismo orden (2 contenido, 3 Fayet–Iliopoulos, 4 up cúbica, 5 paridad, 6 masas, 7 fuerzas) y con la misma clasificación (a)–(g).
Corrección de `local-skeptic-3` (efe1599c): la regla que quita contenidos sin par Q, octete, sextete ni triplete débil solo vale si no hay ningún vector con las cargas de e, u o (3,2,5/6) por debajo de M_s.
Aquí no se quita ningún contenido por esa regla: las fuerzas solo puntúan.
De cada superviviente: extras, masas ajustadas, top cúbico (una familia pesada, la segunda a cero) y si tiene cargas fraccionarias.

**Se declara mejor que 2790 (2, 0)** si queda delante en la clasificación (a)–(g). **Mejor que el contenido 28** no se declara con estos filtros; se dice solo en qué puntos lo iguala o supera
(extras, cargas enteras, masas ajustadas).

**Final.** Los dos o tres mejores con el motor modular exacto (`z3xz6_engine.py`) y uno al menos con un programa que no comparta código con el índice. Si no hay supervivientes, el resultado es el negativo con su alcance exacto,
y el motor se pasa a dos modelos con δ elegidos al azar entre los que superan la prueba de color.
