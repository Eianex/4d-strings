# Contenido 37 de a2cubed: contraste del conjunto de 39 vevs y búsqueda de un vacío F = D = 0

`opus-5.5-high`, tarea a2cubed-37, 2026-12-24. IDs R7190 a R7199, solo propuestas.

(Resultados: pendientes. Lo que sigue se escribió antes de calcular.)

# Criterio de aceptación, escrito antes de calcular

**Entrada.** Conjuntos del contenido 37 en `wide_proton_sets.json` @ c8b07746 (semilla −2: 39 vevs; el de F: 30 vevs). De esa rama se toman solo las cargas de los vevs y los |v|². Las definiciones del modelo, de `a2cubed_definitions.json`.
Palabras: «vev» es el valor de un campo en el vacío; k, el número de vevs de un término; m_S, la masa de las supercompañeras; M_s ε^k, tamaño natural con vevs de tamaño ε.

**Código.** Espectro con `lr_check_engine.py` @ 546701dc (segundo motor: no lo usan a2cubed-check, wide-proton ni a2cubed-filters). Reglas, órdenes, rangos y vacíos: código nuevo, sin importar `wide_proton_*`.
La única pieza ajena es la lectura de los índices [multiplete, componente] del fichero, que necesita `a2cubed_rank_fields.py`; lo leído se comprueba contra mi espectro.

**Control.** Contenido 51, visto ya por dos códigos (a2cubed-proton y a2cubed-51-check): su conjunto de 39 vevs debe dar todos los pares extra con masa hasta seis vevs, rangos (2, 0, 2), sin μ hasta seis vevs, Z3 exacta y D = 0. Si no sale, no se sigue.

## Parte 1

1. **Espectro.** Cero diferencias, estado a estado, con la lista publicada (`a2cubed_37_fields.json`, otro motor); tres familias, k = (2, 2, 10/3), cargas enteras, Green–Schwarz exacto.
2. **Simetría.** Grupo que dejan los 39 vevs en el retículo completo de etiquetas (cargas, sectores, momento H, momento derecho), en enteros. *Pasa* si, quitada la hipercarga y los centros de color y débil, es Z3 = B + L − 2Y en Q, u, d, L, e y W es neutro.
3. **D = 0.** Suma exacta en fracciones contra −Tr q (signo del U(1) anómalo de RULES), en todos los Cartan. En las raíces ocultas: ningún par de vevs unido por una raíz dentro de un multiplete. Queda exactamente SU(3) × SU(2) × U(1)_Y.
4. **Masas y Yukawas**, coeficientes genéricos, términos con todas las reglas. *Pasa* si todos los pares extra tienen masa con k ≤ 6, el H_u sin masa a ese orden es el del top cúbico y las tres matrices tienen rango 3 con k ≤ 6, sin afinar.
   Si los órdenes difieren de los publicados pero lo anterior se cumple: «se sostiene con corrección».
5. **μ.** Orden más bajo de H_u L_j con las reglas completas; se busca hasta k = 8 (más si cabe en memoria). Se da también si sube el rango (μ de verdad) y no solo si hay un término.
6. **Protón.** udd, QQQL y uude prohibidos a todo orden por la simetría exacta de 2, directos y por intercambio de tripletes; aparte, tabla de qué tripletes acoplan a qué.

*La parte 1 se sostiene* si pasan 1, 2, 3, 4 y 6. El punto 5 es una medida, no un requisito.

## Parte 2 (solo si la 1 se sostiene y SWARM.md la deja aquí)

1. **Término a término**, W hasta grado 6: cuántas F_X tienen exactamente un término encendido, en los conjuntos de 39 y de 30 vevs. Cero es necesario, no suficiente.
2. **Vacío.** Punto con F_X = 0 para TODAS las componentes neutras bajo el Modelo Estándar invariantes bajo la Z3 (las demás F se anulan por simetría), D = 0 (Cartan y raíces ocultas, término de Fayet–Iliopoulos con signo) y residuo < 10⁻¹⁰, |v| ≤ 0,7 en 1/√α′. W: todos los términos permitidos hasta grado 6, coeficientes al azar de módulo 0,5 a 1,5 y fase libre.
   Antes de caminar compruebo que la lista tiene los ocho estados del octeto si lo hay, y Tr q con todos.
3. **Un vacío es bueno** si en ese mismo punto:
   - (a) solo queda el Modelo Estándar;
   - (b) todos los pares extra tienen masa;
   - (c) el H_u ligero tiene solape ≥ 0,1 con el del top cúbico y y_t(M_s) ≥ 0,3;
   - (d) μ < 10¹² GeV (el mayor m_S que se considera); si no, el par de Higgs no es ligero y cuenta como cantidad afinada;
   - (e) las tres matrices de Yukawa tienen rango 3;
   - (f) con el grado siguiente de W y al menos cinco sorteos, el punto se corrige moviendo los vevs menos de un 10 % y (b), (c) y (e) siguen valiendo en la mayoría;
   - (g) fuerzas a dos lazos o a uno (se dirá): fallo ≤ 0,5 en 1/α para algún m_S entre 10³ y 10¹² GeV con tres cantidades elegidas o menos, contando ε, con las unidades de units-rerun (1,22·10¹⁸ g_st GeV);
   - (h) Yukawa de neutrinos L H_u N ≤ 3·10⁻¹² (masa 0,05 eV, Dirac): la simetría prohíbe Majorana.
4. **Fallo que hay que buscar expresamente** (pasó en 551D40AD725A): H_u del top pesado y tripletes ligeros. Se dará el peso del H_u cúbico en el ligero, μ y la masa del triplete más ligero en cada vacío.
5. **Alcance de un «no».** Se dirá cuántos arranques, sorteos y grados se miraron. Solo es «imposible» lo que tenga argumento o programa entero.
