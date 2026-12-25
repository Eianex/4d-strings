# B565D9970A05, clase 18: descenso conjunto sobre el conjunto plano

Tarea `b565-descent`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7590 a R7599 (solo propuestas). Sin resultados todavía: este fichero contiene solo los criterios.

# Criterios, escritos y subidos antes de calcular

**Leído antes de escribirlos.** `reports/b565-degree9.md` (@ 729e9827), `reports/twist-phase.md` (@ 9da8d1e7), `b565_walk.py`, `b565_top_rule_walk.py`, `b565_top_rule_true.py`, `b565_top_rule_couplings.py`, `b565_degree9_{solve,three,count,check}.py`, `twist_phase_zeros.py`, y el programa de la regla de imágenes para cero y dos campos de giro (`e16b_couplings_zeros.py`, rama `e16b-couplings`). Lo único calculado antes de escribir esto es una cuenta de la tabla ya existente (cuántos términos de W hay por grado y por número de campos de giro); ningún descenso, ningún vacío.

**Lo que ya se sabe de esa cuenta** (tabla de la clase 18 con W hasta grado 10, 74 campos): los 21 cúbicos y los 62 cuárticos de W son exactos; no hay ningún cuártico de W sin valor. Los 36 cuárticos sin valor del contenido llevan un estado con oscilador (cuatro estados que no están entre los 74 campos); en la tabla solo tocan 3 términos de masa (2 de N N, 1 de L H_u N). W no tiene ningún término de grado 5 con cuatro campos de giro (8 sin giro, 2 con dos): la forma cerrada de cinco campos (cuatro T y un E) no se aplica a W en esta clase.

## 1. Coeficientes

* (a) **Cuárticos que faltan.** Se dice cuáles de los 36 entran en la tabla y si el método (que no trata estados de giro con oscilador) los da. Si no los da, quedan al azar y se cuentan.
* (b) **Regla de ceros.** Para cada término de la tabla de grado total ≥ 5 (W y tensores de masas, Yukawas y protón): con cero o dos campos de giro, la regla de imágenes (`Closure.zero`); con cuatro, la regla de sumas por nivel (`Levels.zero`). Por orden de grado, con un tope de tiempo total de 25 minutos y de 60 s por término; se dice hasta qué grado llegó y cuántos términos quedan sin mirar. Un término que la regla anula se quita de la tabla; las combinaciones invariantes ocultas de W se calculan otra vez sobre los monomios que quedan (una combinación que necesita un monomio nulo desaparece). La regla es una cota inferior de los ceros: «no cero por la regla» sigue siendo al azar.
* (c) **Valores exactos de cinco campos** (cuatro T y un E): se buscan en W y en los tensores; solo se calculan los repartos sin estado excitado donde la integral directa converge (el informe twist-phase no se fía de la continuación). Si no hay ninguno aplicable, se dice.
* (d) Se da la tabla: términos por grado, exactos, cero por regla, al azar. **Cinco sorteos** de los que quedan al azar (semillas 2000 a 2004 para grado ≥ 5 de W; los términos de masa, seis sorteos 100 a 105 como antes).
* (e) **Vacío de grado 10 otra vez:** el primer punto de `data/b565_degree9_cert_seed1_degree10.json.gz` se resuelve con la tabla nueva en cada sorteo (mínimos cuadrados en log v, apagando el campo más pequeño que sea factor de una ecuación que no cierre, como en `b565_degree9_solve.reduce`). Cuenta solo con V < 10⁻⁵⁰ en 113 bits (`sharp` + `fine`), residuo relativo < 10⁻⁹ en F y en D calculado en 113 bits, los 24 generadores ocultos y los 14 U(1) rotos, y masas contadas a orden consistente (grado total ≤ 10), con umbral de masa max(10⁻¹², 10 √V).

## 2. Los doce puntos y sus umbrales (fijados aquí)

Los de `b565_walk.points`, sin cambios, con las masas a orden consistente:

| nº | punto | pasa si |
|---|---|---|
| 2 | μ | μ ≤ 10¹⁰ GeV |
| 3 | H_u ligero es el del top | peso ≥ 0,9 |
| 4 | Q, d y octete extra con masa | ninguno por debajo del umbral de masa |
| 5 | e extra con masa | ninguno |
| 6 | L y triplete débil extra con masa | ninguno |
| 7 | fuerzas | fallo en 1/α ≤ 0,5 (un lazo más desplazamiento medio de dos, umbrales con las masas reales de los pares) |
| 8 | protón, dimensión 5 | log₁₀ m_S necesaria ≤ 10 |
| 9 | protón, dimensión 6 | log₁₀(ritmo / límite) ≤ 0 |
| 10 | jerarquía up | rango 3, charm/top ≤ 0,03 y up/top ≤ 10⁻³ |
| 11 | bottom/top | entre 10⁻³ y 0,1 |
| 12 | tau/bottom | entre 0,1 y 10 |
| 13 | neutrino más pesado | entre 0,03 y 0,5 eV |

Añadidos, que no cambian los doce pero se exigen para llamar a un punto «candidato»: **up/top ≥ 10⁻⁶** (el punto 10 de `points` da por bueno un up de 10⁻¹²; la falta señalada era justo esa), **y_t ≥ 0,4**, **mayor |vev| ≤ 0,5**. Un punto «pasa los doce» si los pasa en el primer sorteo de masas (semilla 100) y en al menos 4 de 6.

## 3. Cuenta en el conjunto plano

En el vacío certificado de grado 10 (y, si hay tiempo, al final del mejor descenso):
* direcciones planas reales = núcleo de la jacobiana de F y D (ecuaciones relativas, variables log v) menos las direcciones gauge; módulos complejos = la mitad.
* **Jacobiana de las doce cantidades contra las direcciones planas**, por diferencias finitas resolviendo otra vez tras cada paso (paso 0,03 en log v). Cantidades continuas: log μ, peso del top, log de la masa más ligera de los grupos 4, 5 y 6, fallo de fuerzas, log m_S de dimensión 5, log ritmo de dimensión 6, log up/top, log charm/top, log bottom/top, log tau/bottom, log neutrino; aparte log y_t. Se dan los valores singulares, el rango (corte 10⁻³ del mayor) de la matriz entera y de la restringida a las cantidades que fallan.
* **Qué puede decir la cuenta.** Los doce puntos son desigualdades: no gastan direcciones. La cuenta **excluye** solo si las cantidades que fallan dependen entre sí en el punto (rango menor que su número) *y* la misma dependencia se repite en los puntos de los descensos, de forma que la combinación fijada queda fuera de su ventana. Si el rango iguala o supera el número de cantidades que fallan, pasar todas a la vez **no está excluido por cuenta** (primer orden, local). Es *numerical*, no una demostración.

## 4. Descenso conjunto

* **Coste** (suma, cada término cero dentro de su ventana; q = cantidades de un sorteo de masas, semilla 100, a orden consistente):
  2·max(0, fuerzas − 0,5) + 0,7·max(0, dim5 − 10) + 0,5·max(0, dim6) + max(0, −6 − log up/top) + max(0, log up/top + 3) + 2·max(0, log(charm/top / 0,03)) + max(0, −3 − log bottom/top) + 2·max(0, log bottom/top + 1) + max(0, |log tau/bottom| − 1) + 0,5·[max(0, log(0,03/ν)) + max(0, log(ν/0,5))] + 0,6·max(0, log μ − 10) + 10·max(0, mayor |vev| − 0,5).
  Restricciones duras en cada paso aceptado: y_t ≥ 0,4, peso del top ≥ 0,9, ningún par sin masa más que al empezar, mayor |vev| ≤ 0,6, mismo número de campos encendidos, residuo relativo < 10⁻⁹.
* **Método:** el de `b565_degree9_three.descend` (gradiente por diferencias finitas, proyectado sobre las direcciones planas, resolver otra vez en cada paso, paso al azar cuando el gradiente proyectado no baja).
* **Arranques:** A = segundo punto de `data/b565_degree9_cert_seed1_degree10.json.gz` (fin del descenso anterior); B = primer punto del mismo fichero (vacío de grado 10); C = fin del «descent on forces» de `data/b565_degree9_three.json`. Cada uno se resuelve primero con la tabla nueva.
* **Desviación declarada de antemano:** el encargo pide una hora por sorteo; el presupuesto total son cuatro horas, así que: sorteo 0 desde A, 40 minutos; sorteo 1 desde B, 30 minutos; sorteo 2 desde C, 30 minutos. Sorteos 3 y 4: solo se resuelve y certifica en ellos el vacío y el mejor punto final (sin descenso largo). Si el tiempo no llega ni a eso, se dice.
* **Todo punto que se dé** lleva su certificado: V < 10⁻⁵⁰ en 113 bits, residuos relativos de F y D en 113 bits, generadores rotos, y las masas contadas otra vez a orden consistente en el punto certificado.

## 5. Tabla del mejor punto

Mejor = menor coste entre los finales certificados. Para él: cocientes de masas de quarks y leptones (seis sorteos de masas: mínimo, mediana, máximo), mezcla de quarks si sale sin más código (ángulos de la matriz entre los estados propios de up y down), μ, neutrinos, protón de dimensión 4, 5 y 6 (la paridad de materia exacta prohíbe la dimensión 4: se dice, no se calcula), fuerzas con las masas reales de los pares (el cálculo de `b565_walk.py`: un lazo más desplazamiento medio de dos lazos; se dice que no es una integración de dos lazos completa si no lo es), grupos ocultos que quedan, y el **número de cantidades elegidas a mano**: los módulos complejos del conjunto plano en ese punto, porque nada en el cálculo (supersimetría sin romper) los fija. Comparación con E62FC0CF2572 y con el punto antiguo del 28 con los números de sus informes, sin recalcular.

## 6. Veredicto

* **Vivo, candidato:** un punto certificado que pasa los doce con los añadidos de §2 en al menos dos sorteos de los coeficientes al azar. Es solo «candidato» hasta que un segundo código lo compruebe; se guarda con nombres de campo para `b565_degree9_check.py check`.
* **Abierto:** ningún punto pasa los doce, pero la cuenta de §3 no lo excluye y algún descenso seguía bajando al acabarse el tiempo, o quedan arranques sin probar.
* **En reserva:** los tres descensos se paran (cuatro intentos seguidos sin paso aceptado, incluidos los pasos al azar) con al menos dos puntos fallando en todos los sorteos, o las cantidades que fallan solo pasan con algún |vev| > 0,6; o la cuenta de §3 excluye.
* «No encontrado» no es «imposible»: una búsqueda vacía da como mucho «en reserva», nunca «apartado».

**Límites conocidos de antemano.** Un solo código y un solo autor. Los coeficientes de grado ≥ 5 que la regla no anula siguen al azar. La regla de ceros con campos E no tiene ningún cero comprobado por integración. Supersimetría sin romper, sin Kähler. Un proceso, `nice -n 10`, ≤ 2,5 GB, sin pytest ni Lean.
