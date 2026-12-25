# B565D9970A05 clase 18, rehecha con la regla de selección corregida

Tarea `b565-redo`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7660 a R7669 (solo propuestas). Sin PR.
**Este fichero contiene por ahora solo los criterios, subidos antes de calcular.** El informe se escribe encima cuando haya resultados; los criterios quedan al final sin cambios y las desviaciones se listan.

---

# Criterios, escritos y subidos antes de calcular

**Leído antes.** `reports/rule-i-audit.md`, `exact-higher.md`, `b565-descent.md`, `local-b565-second.md` (primera parte), el tablón #857, y el código `b565_walk.py`, `b565_descent.py`, `exact_higher_apply.py`, `b565_degree9_check.py`, `b565_ceiling.py`. Lo único mirado de datos: el techo ya guardado `data/rule_i_audit_b565_ceiling_exact.json` (para fijar abajo qué clases se caminan). No se ha calculado nada.

## 1. Tablas completas y la herramienta `check`

* Tabla: `RULE_I=exact b565_walk.py table ../data/b565_classes.json 18 T.pkl 10 8 7 6 6` (orden de `rule-i-audit` §6), luego `b565_top_rule_walk.py exact`, `b565_descent_zeros.py apply` con `data/b565_descent_zeros.json` y `exact_higher_apply.py table` con los valores guardados de grado 5 y 6 (`data/exact_higher_b565_{five,six_two,six_masters,six_new}.json`, en ese orden; el último manda).
* **Comparación con el segundo código** (igualdad exacta; si no, se da la diferencia y su ejemplo más pequeño):
  W por grado 3 a 10 dentro de un invariante, antes de quitar ceros: 21, 62, 10, 242, 712, 2584, 5935, 18 409 (`rule-i-audit` §2);
  frente a la tabla de `exact-higher` (`/tmp/exact-higher/t18raw.pkl` + `flagged.pkl`, regenerable): en los 17 tensores deben entrar **3880** términos más y salir **803**; en W salir 1092. Se da la cuenta por tensor.
* `check` (`b565_degree9_check.py`): Q, ξ y los operadores de raíz se leen con todos sus dígitos (`mp.mpf` del texto, sin pasar por `float`). **Pasa** si (i) sigue diciendo SÍ en los tres puntos de `data/b565_descent_cert_draw2000.json.gz` con los mismos V; (ii) dice SÍ en `c14c_chosen_cert_degree10_descent_high1001.json.gz` de la rama `c14c-chosen`, donde antes decía NO, con el mismo V que `c14c_chosen.py check`.

## 2. Número de referencia: el vacío de grado 10 (B), tablas completas, cinco sorteos

* **Sorteos de W** (lo que sigue al azar: grado ≥ 5 sin valor calculado): semillas 2000 a 2004, sorteo nuevo sobre la tabla completa (`m.draw`), con los valores calculados de grado 5 y 6 impuestos como en `exact_higher_apply.constrained`.
  **Dos leyes, las dos se dan siempre:** (U) módulo uniforme en 0,5 a 1,5, fase libre (la del código); (L) módulo log-uniforme en 1/3 a 3, fase libre. Mismas semillas.
* **Sorteos de masas** (términos de los tensores sin valor): semillas 100 a 105, con la misma ley que W en cada caso.
* **Cómo se llega al cero:** el punto B de `data/b565_descent_points.jsonl` («draw H | B, degree-10 vacuum», cero de la W incompleta) se sigue por homotopía hasta la W nueva (11 pasos; 21 si falla) y de (U) a (L). Si un seguimiento no llega se dice; no se busca por otro lado en esta sección.
* **Cuenta como vacío** solo con V < 10⁻⁵⁰ en 113 bits (`sharp` + `fine`), residuos relativos de F y D < 10⁻⁹ en 113 bits, 24 de 24 generadores ocultos, rango 14 de las U(1); y además SÍ de `check` (multiprecisión) sobre el certificado guardado con nombres de campo.
* **Masas a orden consistente** (grado total ≤ 10), umbral de masa max(10⁻¹², 10 √V) en unidades de cuerda.
* **Las comprobaciones (doce de `b565_walk.points`, numeradas 2 a 13, más la ventana de μ = trece):**
  2 μ ≤ 10¹⁰ GeV (la antigua, se da); **2v μ en la ventana 10² a 10⁴ GeV** (la que cuenta aquí); 3 peso del H_u del top ≥ 0,9; 4 Q, d, octeto con masa; 5 e con masa; 6 L y triplete débil con masa; 7 fuerzas ≤ 0,5; 8 protón dim 5, log m_S ≤ 10; 9 protón dim 6 ≤ 0; 10 jerarquía up (rango 3, charm/top ≤ 0,03, up/top ≤ 10⁻³); 11 bottom/top entre 10⁻³ y 0,1; 12 tau/bottom entre 0,1 y 10; 13 neutrino entre 0,03 y 0,5 eV. Añadidos como en `b565-descent`: up/top ≥ 10⁻⁶, y_t ≥ 0,4, mayor |vev| ≤ 0,5.
  «Pasa» una comprobación en un sorteo de W si pasa en al menos 4 de los 6 sorteos de masas; «segura» si pasa en los 6.
* **El número de referencia** es, por ley: para cada uno de los cinco sorteos de W, cuántas de las trece pasan; se da mínimo, mediana y máximo sobre los cinco, y la lista de las que pasan en los cinco. **N elegidos contra M reproducidos:** N = direcciones planas reales no gauge en el punto (módulos reales; §3) en la primera columna, N + 2 (masas del octeto y del triplete débil elegidas) en la segunda; M = comprobaciones que pasan en los cinco sorteos. Si μ no cae en la ventana, se da la alternativa «μ elegido» contando un número más.

## 3. Conjunto plano y descenso conjunto

* **Cuenta** en B (sorteo 2000, ley U; si hay tiempo, también ley L): campos encendidos, direcciones planas reales, gauge, módulos; jacobiana de las cantidades (las de `b565_descent.SCORES`) contra las direcciones planas por diferencias centradas de paso 0,03 resolviendo otra vez; rango de las que fallan (corte 10⁻³ tras escalar cada una por su mayor pendiente). «Excluye por cuenta» solo si el rango de las que fallan es menor que su número; si no, «no excluido por cuenta» (primer orden, local).
* **Descenso desde B** con `b565_descent.gauss_newton` (el método que funcionó), coste de `b565-descent` §4 con un solo cambio fijado aquí: el término de μ pasa a 0,6·[max(0, log μ − 4) + max(0, 2 − log μ)] (ventana). Restricciones duras iguales. Primera columna: 4 minutos sobre el up y luego conjunto, 25 minutos en total, sorteo 2000 ley U. Segunda columna (octeto y triplete débil elegidos): 12 minutos desde el final de la primera. Si sobra tiempo, lo mismo en otro sorteo; se dice lo hecho.
* **Todo punto que se dé** (B en cada sorteo y ley, finales de descenso): certificado como en §2, guardado con nombres de campo y pasado por `check`; sus trece comprobaciones con seis sorteos de masas; y llevado a otro sorteo de W (2001) para ver qué aguanta, si hay tiempo.

## 4. Otras clases

* Techo de las 25 clases (35 filas) con la regla exacta, 6 vevs: se repite `b565_ceiling.py` y se compara fila a fila con `data/rule_i_audit_b565_ceiling_exact.json`.
* **Qué clases se caminan** (regla fijada aquí, con ese techo guardado): la 4, y las dos mejores entre las no caídas distintas de 4 y 18, ordenando por (a) mayor orden mínimo de μ para el H_u del top; (b) menor orden al que el up alcanza rango 3; (c) menor orden al que down y leptones alcanzan los dos rango 3. Con el fichero guardado salen la 3 y la 7 (se comprueba con el techo repetido).
* Para cada una: tabla con la regla exacta (`table … 8 6 4 3 4`), `exact`, un paseo de 300 s a grado 8 (`b565_top_rule_walk.py walk X.pkl 1 300 OUT 8 60 ../data/b565_top_rule_sets.jsonl`, semilla 1) y certificado en 113 bits del mejor punto (`b565_degree9_classes.py certify`). Se da lo que sale; un paseo corto vacío no dice nada de la clase («no encontrado»).

## 5. Tabla comparativa

B565D9970A05 clase 18 (aquí) contra 551D40AD725A carácter 39 (grado 7, dos códigos: R7615, R7648, R7745) y C14C91A0588D (7 de 13 con 3 elegidos, informe `c14c-chosen`): grado del vacío, códigos, ley de sorteos, elegidos, reproducidos, qué falla. Los números ajenos se copian de sus informes sin recalcular y se dice.

## 6. Veredicto

* **Candidato:** un punto certificado que pasa las trece con los añadidos en al menos dos sorteos de W de la misma ley y en las dos leyes.
* **Abierto:** ninguno las pasa todas, la cuenta no excluye, y quedan descensos bajando o arranques sin probar.
* **Apartado:** solo por razón experimental (E) o matemática (M) nombrada. Nunca por números elegidos ni por búsqueda vacía. «No encontrado» no es «imposible».

**Límites conocidos de antemano.** Un autor; el segundo código (`b565_second_*`) solo se usa para las cuentas de la tabla. Coeficientes de grado ≥ 7 (y parte del 6) al azar. Los términos nuevos de los tensores no han pasado por la regla de ceros. Supersimetría sin romper, sin Kähler, sin umbrales de cuerda. Un proceso, `nice -n 10`, ≤ 2,5 GB, sin subagentes, sin pytest ni Lean. Presupuesto cuatro horas: si no llega a §4 o §3 se dice hasta dónde.
