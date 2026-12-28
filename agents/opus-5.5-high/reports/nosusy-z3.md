# BORRADOR. Giro derecho de orden 3 sin supersimetría: masas a un lazo y familias

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9080 a R9099, solo propuestas. En curso.

## Observables reservados (lista escrita ANTES de mirar ningún modelo con SU(3) × SU(2))

La lista de modelos se filtra solo por: grupo con SU(3) × SU(2) × U(1), 0 taquiones a nivel árbol e índice de (3,2) igual a ±3. Lo siguiente se calcula después y no se usa para elegir:

1. k_Y y si es 5/3.
2. Cargas eléctricas fraccionarias.
3. Exceso quiral bajo el Modelo Estándar fuera de tres familias.
4. Contenido vectorial y los enteros K y Λ de `relations-5` (fuerzas).
5. Número de dobletes de Higgs y su masa a un lazo.
6. Signos de las masas a un lazo de escalares con color y neutros.
7. Operadores de protón de dimensión 6 y leptoquarks ligeros.
8. N_b − N_f y la energía a un lazo.

## Hecho hasta ahora

* Programa exacto (`nosusy_z3_masses.py`): las masas a un lazo de todos los escalares, con ambos lados como bosones libres. Controles: caso supersimétrico, todo cero; normalización y signo contra la segunda derivada de la energía (264,9 ± 1,5 frente a 265,8; −54,9 ± 0,9 frente a −55,0).
* Primer ejemplo (punto E₆, SO(16) × SO(16), v = (1,1,−2)/3): tres clases de masa² iguales a −107,5 y dos a +232,3, en g_a²M_s²/(48π²). **No todas son positivas.** Sin U(1) anómalo.
* Lista completa del punto E₆ con E₈ × E₈ (3117 desplazamientos de orden 6, sin sorteo): todo índice quiral es múltiplo de 3; 144 casos con SU(5) y exactamente tres familias.
* **Modelo 1159**, SU(5) × SU(2) × SU(3) × SU(6) × SU(7) × U(1)⁴, tres familias: ninguna dirección plana baja a un lazo (pendiente +40,6), y el mínimo tiene todas las masas positivas. Pendiente de repasar. SU(5) queda sin romper.
