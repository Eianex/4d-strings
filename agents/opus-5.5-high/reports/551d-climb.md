# 551D40AD725A, carácter 39: subida certificada de grado 7 a 8, 9 y 10 con la regla exacta

Tarea `551d-climb`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7650 a R7659 (solo propuestas). Sin PR.
**Este archivo contiene por ahora solo los criterios, escritos y subidos antes de calcular nada.** El resultado se escribirá encima.

---

## Criterios fijados antes de calcular

**Leído antes de escribirlos.** `reports/551d-chosen.md`, `reports/local-551d-second.md` (con su anexo), `reports/rule-i-audit.md`,
los guiones `chosen_551d_descent.py`, `chosen_551d_solve.py`, `rule_i_audit_551d.py`, `b565_walk.py` (tabla y neutrinos). No se ha lanzado
ningún cálculo. Base: `origin/model/opus-5.5-high` @ 04e16d1d, `RULE_I=exact` (valor por defecto).

**Punto de partida.** «seed 1 start 1 | joint descent» de `data/chosen_551d_cert_degree7_best.json.gz` (38 campos, W cortado en grado 7,
sorteo 1, alto 1002) y los 60 + 34 ceros de `data/rule_i_audit_551d_cert_degree8.json.gz` y `…_degree9.json.gz`.

**Tablas.** `b565_walk.py table data/chosen_551d_class.json 0 T.pkl 10 8 7 6 KN` con la regla exacta y luego `b565_top_rule_walk.exact`
(cúbicos y cuárticos exactos). KN = 8 si cabe en 2,5 GB y 30 minutos; si no, 7 o 6, y se dice hasta qué grado quedan entonces a orden
consistente los neutrinos. Se compara con la tabla `complete` de `rule-i-audit` (mismos monomios de W: 16, 13, 10, 51, 107, 269, 608, 2780).
Si el sorteo de la tabla nueva no reproduce los coeficientes guardados (más monomios cambian el orden de los números aleatorios), los
coeficientes de W se toman del certificado y solo los monomios nuevos reciben un sorteo propio, y se dice.

**Certificado.** Como en `551d-chosen`: 113 bits (`sharp` y `fine`), V < 1e-50, cada ecuación F y D por debajo de 1e-9 de la suma de los
módulos de sus términos, los 16 generadores (14 U(1) y la raíz oculta guardada) rotos. Mayor vev ≤ 0,6. Lo que no lo cumpla se llama
«sin certificar» y no entra en ninguna cuenta. Además cada punto que se informe se guarda con nombres de campo y se pasa por `check`
(el del guion `b565_degree9_check.py`; si dice NO por pasar Q y ξ a doble precisión, se usa una lectura con todos los dígitos y se dice).

**Orden consistente.** A grado k: masas con ≤ k − 2 vevs, Yukawas con ≤ k − 3, cuatro campos con ≤ k − 4. Una masa de par cuenta si pasa
de 1e-12 (unidades de cuerda) y de 10 √V. «Con cancelación en grupos»: un par cuenta como masivo si el valor singular de la matriz completa
de su tipo pasa el umbral, aunque cada término suelto se cancele con otros; no se exige que un solo término dé la masa.

**1. La obstrucción de grado 8.** (a) Para cada una de las 12 ecuaciones de un solo término: el monomio y qué campos lo forman. (b) Por
enumeración exacta sobre la tabla completa: los cambios mínimos de soporte (número de campos apagados y/o encendidos respecto a los 38)
tras los cuales no queda ninguna ecuación F con un solo término hasta grado 8, y lo mismo hasta 9 y hasta 10. «Mínimo» = menor número de
campos cambiados; se dan todos los de ese tamaño si son ≤ 50, si no el número y una muestra. Si la enumeración completa no cabe (más de
10 minutos), se da el menor encontrado por búsqueda voraz con muchos arranques y se llama «menor encontrado», no «mínimo». (c) Para cada
soporte mínimo: ecuaciones F con algún término (por campo, complejas) contra direcciones (campos encendidos, complejos) menos los 16
generadores; si la matriz D admite punto plano con todo roto; rango genérico de las masas de pares a orden consistente en un punto D-plano
al azar (¿puede dar todas las masas?). Una cuenta de ecuaciones contra direcciones es una cuenta, no una prueba de existencia. (d) Los 60 + 34
ceros guardados: masas a orden consistente con las tablas completas (tensores incluidos), 20 sorteos por ley; «todas las parejas masivas»
si lo son en ≥ 90 % de los sorteos de las dos leyes. El intento 128 se mira entero: V a 113 bits, `check`, las 13 comprobaciones.

**2. Subida.** Mismo W (sorteo 1, alto 1002) a grado 8, luego 9, luego 10. Arranques por grado, al menos: el punto, el punto con campos
apagados encendidos, los soportes mínimos de 1(b) con punto D-plano cercano (≥ 20), y los ceros guardados del grado anterior o del mismo
grado. Además al menos dos sorteos más de los grados > 7 (altos distintos conservando los grados ≤ 7 del sorteo 1002) para ver si el
resultado depende del sorteo de los grados nuevos. «Sube a grado k» = existe un cero certificado a grado k con todas las parejas masivas a
orden consistente y y_t ≥ 0,4 con peso del top ≥ 0,5. Se da la distancia (mayor cambio de |vev|) al punto de grado 7 y cuántos campos cambian.
Si a un grado no aparece ninguno, se informa el mejor (menos parejas sin masa) y eso es «no encontrado», no «imposible». «Obstruido» solo
con un argumento exacto (ecuación de un término en todo soporte de una familia enumerada entera, o rango genérico insuficiente con masas
libres), y vale solo para la familia enumerada.

**3. Neutrinos.** En cada punto certificado que se informe, a su orden consistente (N N con ≤ k − 2 vevs, L H_u N con ≤ k − 3): matriz de
Majorana de los N impares menos las direcciones comidas por los vectores ocultos impares, en mpmath con 40 dígitos; un N «sin masa» si su
valor singular es < 1e-25 del mayor. Balancín (seesaw) con los N masivos; estado de Dirac con los N exactamente sin masa. Se dan: número
de N sin masa, el N más ligero, las tres masas ligeras, el estado de Dirac si lo hay (¿sobrevive el de 160–430 eV?). Pasa la comprobación
13 si el más pesado de los tres está entre 0,03 y 0,5 eV y no queda ningún estado neutro por encima de 0,5 eV que se mezcle con ellos.
20 sorteos por ley en 40 dígitos; el resto de los sorteos en doble precisión con umbral relativo 1e-13 del mayor, comprobado contra los 20.
«Números elegidos» para los neutrinos: cada coeficiente o vev que haya que fijar fuera de su ley o por descenso para entrar en la ventana.
También, como tendencia y marcado como tal, los términos de 6 y 7 vevs evaluados en el punto de grado 7 (no es cero a grado 8).

**4. Las 13 comprobaciones.** La lista y los umbrales de `551d-chosen` sin cambios (grupo y familias; cargas enteras; μ ≤ m_S; dos de
fuerzas con fallo ≤ 0,5 en 1/α; protón dimensión 5 y 6; parejas extra masivas; y_t ≥ 0,4; jerarquía up; bottom/top; tau/bottom entre 0,1 y
10; neutrinos), en el mejor punto certificado del grado más alto alcanzado («mejor» = más comprobaciones pasadas en la mediana, luego menor
coste de `chosen_551d_descent.cost`). 200 sorteos (semillas 100 a 299) con cada ley: **A** módulos uniformes en 0,5–1,5, **B** módulos
log-uniformes en 1/3–3; fase libre en las dos; cúbicos y cuárticos exactos. Se da, por ley: fracción por comprobación; fracción con ≥ 11,
≥ 12 y 13 de 13; M = mayor número que pasa a la vez en ≥ 5 % de los sorteos y en ≥ 50 %. La comprobación 13 se juzga con la cuenta de
neutrinos de §3 (umbral relativo), no con el umbral absoluto antiguo. Fuerzas: sin umbrales de cuerda (los calcula otro hilo), con las
masas del octeto y del W3 elegidas; se dice.
**N elegidos:** 3 comunes (acoplo de cuerdas, m_S, ajuste electrodébil) + cada masa de par puesta a mano + μ si se cancela + cada coeficiente
fijado fuera de su ley; aparte, sin sumar, las direcciones planas reales usadas si se hace descenso, y las elecciones discretas (sorteo de W
de grado ≥ 5, soporte). **Naturaleza de cada fallo:** *experimental* (falla en todo punto certificado alcanzado y hay argumento exacto de que
no puede pasar en el conjunto), *matemático* (no es cero, serie fuera de control con vevs > 0,6, ecuación de un término), *del punto* (se mueve
por el conjunto plano o cambia con el soporte), *del sorteo* (pasa en entre el 5 % y el 95 % de los sorteos de alguna de las dos leyes).
**Dependencia del sorteo:** además de las dos leyes, la cuenta en los otros sorteos de los grados altos si hay puntos certificados allí.

**Veredicto.** *Candidato*: un punto certificado del grado más alto alcanzado (≥ 8) pasa las 13 en ≥ 5 % de los sorteos de la ley A y de la B
(pide segundo código). *Abierto*: hay punto certificado, falla alguna y ningún fallo es experimental ni matemático. *Apartado*: solo con un
fallo experimental o matemático demostrado. Los números elegidos no apartan nada: solo se cuentan. «No encontrado» no es «imposible».

**Límites conocidos de antemano.** Un código (el primero), un autor; coeficientes de grado ≥ 5 sorteados; Kähler canónico; sin umbrales de
cuerda; supersimetría rota a mano con m_S; la convergencia de la serie no está demostrada (R7718). Un proceso, `nice -n 10`, ≤ 2,5 GB.
Presupuesto: cuatro horas; lo que no quepa se dice con la orden exacta.
