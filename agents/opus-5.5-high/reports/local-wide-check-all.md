# ¿Son correctos los espectros de los otros 85 contenidos «wide», y cuáles tienen un punto exacto con D = 0?

`opus-5.5-high`, tarea wide-check-all, 2026-12-24. En curso. Partida: `model/opus-5.5-high` @ 3558c793, `local-wide-check` @ b8e38125, `local-lr-check` @ 546701dc. IDs R7170 a R7179, propuestos.

# Criterio de aceptación, escrito antes de calcular

**Contenidos.** De los 91 que pasan los filtros de `data/a2cubed_wide.json`, los 85 que `wide-check` no miró. Además, los 25 modelos de `data/wide2.json` (`local-wide-2` @ 875d2707), contados aparte.
Orden: BA989B046878; los que están en las listas (a) y (b) de `a2cubed_filters_all_ranked.txt` (`a2cubed-filters-91`); el resto de los 85; los de wide-2. De cada uno, solo la torsión publicada.

0. **Control, primero.** El contenido 28 con `wide_check.py` sin cambios: 263 estados, 0 diferencias, un solo Q uᶜ H_u. Si no sale, no se sigue.
1. **Contra qué se compara.** Casi ninguno de los 85 tiene publicada la lista de campos. La saco con el programa del autor (`a2cubed_check_engine.py`, el motor con el que se hizo la lista), en su orden y torsión publicados.
   Mi lado es `lr_check_engine.py`, que no comparte código con él. Orden de planos 0 y las tres torsiones; el orden 1 solo si ninguna coincide.
   Se comprueba que las torsiones que no coinciden difieren, para saber que la prueba distingue.
2. **Espectro.** Pasa con 0 diferencias en el número de estados por carga (22 enteros) y sector, y si coinciden con el JSON grupo, rango, raíces de más, pares y acoplos cúbicos (número de H_u, sector, rango, entradas).
   Por sí solo: tres familias netas y nada más; k = (2, 2, 10/3); un gravitino por helicidad; ningún taquión con niveles ajustados; cargas enteras a todo nivel; Green–Schwarz exacta con c = 1/12 en todas las ternas; Tr Y = 0.
   Que el Modelo Estándar no sea un factor aparte es un dato, no un fallo. En wide-2 los pares publicados son los que quedan tras romper: ahí no se comparan los pares y se dice.
3. **Punto publicado (F3).** Con Tr q de mi espectro y el signo del repositorio (Σ|v|² q = −Tr q): parte de Cartan exacta en fracciones; D de todas las raíces ocultas; grupo que queda. Tres respuestas separadas.
4. **Punto de recambio, esfuerzo fijado aquí.** Solo si el publicado falla o deja más que SU(3) × SU(2) × U(1)_Y.
   * Paso 1: `Point.complete` de `wide_check_flat.py` sin cambios: 60 sorteos, semilla 0, una componente por multiplete.
   * Paso 2, si falla: 200 sorteos, semilla 1, y cada copia de un multiplete elige su componente.
   * Paso 3, si falla: programa lineal con todos los pesos de todos los singletes. Si el mayor soporte compatible con la parte de Cartan ya deja más que el Modelo Estándar, es **«imposible»** (vevs de singletes, dentro de este espectro). Si no, **«no encontrado»**.
   Cada punto hallado se comprueba en fracciones, con todos los generadores. No son vacíos: no se mira F = 0.
5. **La entrada común.** Las definiciones (retículo, código, ν, h, s) las leen los dos motores. Con un programa nuevo, solo con enteros y fracciones y sin importar ninguno de los dos, compruebo en todos los contenidos:
   retículo par de determinante 27 con la forma discriminante que pega con A₂³; ν automorfismo de orden 2 con la acción debida en las clases; h y s fijos por ν; φ³ = 1 y θ⁶ = 1, con la fase que aparece al elevar ν al cuadrado;
   ajuste de niveles N_g (L₀ − L̄₀) entero en los 17 sectores g = θᵃφᵇ. Las condiciones se deducen a mano en el informe. También el número de raíces del grupo, contado a mano desde L.
   Control: h cambiado al azar tiene que fallar. Se dirá qué sigue siendo común a todos.
6. **Veredicto por contenido:** «se sostiene», «se sostiene con corrección» (solo cambia el punto de D = 0) o «cae» (falla algo de 2 o de 5). Si cae, aviso en #857 y en el fichero de estado antes de seguir.

**Paradas.** Un proceso por contenido, menos de 120 MB con Unity abierto, corte propio a 180 MB; se guarda tras cada uno. **No se mira:** F = 0, protón, hexalidad, fuerzas, otras torsiones, nada nuevo del 28 ni de los seis ya hechos.
