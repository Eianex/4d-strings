# 551D40AD725A: números elegidos contra cantidades medidas, en un punto certificado

Tarea `551d-chosen`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7610 a R7619 (solo propuestas). Un solo código. Los criterios de abajo se escribieron y subieron antes de calcular.

# Resultado

**Veredicto: abierto.** No hay ningún punto certificado en el que pasen las 13 comprobaciones, y el mejor punto certificado solo existe con W cortado en grado 7, no en grado 10 como pedía la tarea.

Lo primero, lo que salió mal o distinto de lo esperado:

1. **El punto de R7326 no es un cero del W con los coeficientes exactos.** Se reproduce tal cual (V = 8,9e-33 tras Newton, 42 campos encendidos, 14 U(1) rotos, las mismas fracciones de paso, 17 % de sorteos con todo a la vez), pero es un cero de un W en el que TODOS los coeficientes eran aleatorios (módulo entre 0,5 y 1,5), también los cúbicos y cuárticos. Con los 16 cúbicos y 13 cuárticos exactos, las 26 ecuaciones de orden cúbico tienen residuo relativo de orden uno en ese punto. El "5 elegidos, 10 de 13 en el 17 %" de la clasificación era de ese W aleatorio.
2. **No se encontró continuación a grado 10 con todas las parejas masivas.** A grado 10 hay 52 ceros certificados (V ≤ 6e-60), pero ninguno da masa a todas las parejas extra: el mejor deja 2 sin masa. No encontrado no es imposible: las reglas de ceros (twist_phase, b565_descent_zeros) no se aplicaron a 551D y los 3783 coeficientes de grado 5 a 10 son sorteados.
3. **El mejor punto certificado (grado 7) reproduce 11 de 13 en el 39,5 % de 200 sorteos (10 de 13 en la mediana)** con 6 números elegidos sin contar las direcciones planas (28 si se cuentan las 22 direcciones planas reales que usó el descenso). Falla siempre la masa de los neutrinos.
4. **Ese punto no sobrevive al grado 8 con las 13 comprobaciones.** Con el mismo sorteo, a grado 8 hay 64 ceros certificados a distancia 0,02 a 0,3 de él; los más cercanos (0,03) conservan y_t = 0,891 pero dejan una pareja de tipo d sin masa (al orden calculado) y μ cae a 0,4 GeV, por debajo de lo que admiten los charginos. A grado 9, 34 ceros certificados, todos con 4 o más parejas sin masa.

## 1. Reproducción, punto guardado y coeficientes exactos

- Reproducción desde checkout limpio con `tuned_higgs_551d.py` (100 sorteos, grado 6): |F| guardado 1,7e-12, |D| 1,2e-3, V tras Newton 8,9e-33; pasan masas 1,0, top 0,30, up 1,0, bottom 0,61, tau/bottom 0,55, rango 1,0; todo a la vez 0,17; μ mediana 1,2e11 GeV. Coincide con R7326. Estado: numérico (`data/chosen_551d_repro6.json`).
- Guardado con nombres de campo: `data/chosen_551d_cert_r7326_degree6.json.gz` (W aleatorio original, 90 monomios, V = 1,5e-62 a 113 bits). `b565_degree9_check.py check` dice SÍ (F relativo 1,2e-28, D relativo 1,8e-31).
- W → −W: repetido `su3_551d_symmetry.py`: caso 17, 64 automorfismos, 32 con determinante −1, **ninguno** sirve para 551D40AD725A; lo tienen 4 de los 50 modelos del caso. Confirma 551d-su3. Estado: numérico (`data/chosen_551d_symmetry.json`).
- Coeficientes exactos (`chosen_551d_couplings.py`, método de higher_couplings con la fase de twist_phase): 371 cúbicos y 651 cuárticos (588 no nulos; 18 de 24 con cuatro campos de torsión no nulos), sin estados de oscilador, nada desconocido. Controles: dispersión 1,7e-8 (0 o 2 campos de torsión) y 7,4e-8 (4), cruce 7,8e-7, identidad gauge violada 1,4e-16 (cúbicos, 952 ecuaciones) y 4,4e-16 (cuárticos, 1700); con un signo cambiado sube a 0,79–4,47. Estado: numérico, un solo código (`data/chosen_551d_quartic.json`).
- En W de esta clase: los 16 términos cúbicos y los 13 cuárticos son exactos y ninguno es cero. **Queda sorteado:** los 3783 monomios de grado 5 a 10 (10, 51, 107, 263, 606, 2746), proyectados sobre los invariantes del grupo oculto, y todos los términos de masa y de Yukawa con más de cuatro campos.

## 2. Continuación de grado 6 a 10

- Grado 6 con W exacto (semilla 1, seis arranques desde el punto guardado): seis ceros certificados, V entre 2e-69 y 4e-61, a distancia 0,08–0,32 del punto guardado, 42 o 49 campos, 16 de 16 generadores rotos. Tienen y_t 0,36–0,64 pero el H_u ligero no es el del acoplo cúbico (peso del top ≈ 0), μ entre 9e11 y 2e14 GeV, fuerzas 1,4–2,0. `data/chosen_551d_cert_degree6.json.gz`, los seis pasan `check`.
- Paso a paso (6 ceros × 3 sorteos de los grados altos × 6 arranques): a grado 7, 5 certificados de 108 arranques; a grado 8, 0 de 5; nada a grado 9 ni 10. Sus soportes tienen 12–13 ecuaciones de un solo término a grado 7: obstrucción segura del soporte, no del modelo.
- Grado 10 directo (semilla 1): 36 arranques desde el punto guardado, 0 ceros (V se para en 1e-15–1e-17). Podando soportes sin ecuaciones de un término: 52 certificados a grado 10; el mejor deja 2 parejas sin masa (y_t 0,425), los demás 3 o más. Soportes "estrictos": 20 planos en D de 1500, todos con 5 o más parejas sin masa. Tres de ellos están en `data/chosen_551d_cert_degree10.json.gz` (pasan `check`).
- Más cercano que sí continúa y pasa más comprobaciones: los ceros de grado 7 (`cert_degree7_starts`, `cert_degree7_high1001`; los cinco pasan `check`).

## 3. Lo que faltaba, en el mejor punto (grado 7, semilla 1, sorteo alto 1002, final del descenso conjunto)

Certificado: V = 2,7e-69, F relativo 2,5e-32, D relativo 1,2e-34, 38 campos encendidos, 16 de 16 generadores rotos, rango U(1) 14, vev mayor 0,317, menor 1,4e-6. `data/chosen_551d_cert_degree7_best.json.gz`, `check` dice SÍ. 200 sorteos de los coeficientes de masa (`data/chosen_551d_count_best.json`); mediana y percentiles 5–95:

| Cantidad | Valor | Medido (aproximado) / límite | ¿Pasa? |
|---|---|---|---|
| μ | 3,5e10 GeV (2,1e10–5,2e10) | ≤ m_S | 93,5 % |
| Fuerzas, masas calculadas | fallo 1,56 (1,43–1,71) | ≤ 0,5 | no |
| Fuerzas, octete y W3 elegidos | 0,196 (0,11–0,29) | ≤ 0,5 | 100 % |
| Protón dimensión 5 | pide log m_S ≥ 10,9 (10,5–11,1) | m_S ≤ 1e12 | 100 % |
| Protón dimensión 6 | log(ritmo/límite) −0,39 (−2,2 a +1,4) | ≤ 0 | 63,5 % |
| Parejas extra | todas con masa; la más ligera 1,4e11 GeV (color), 1,4e12 (sin color) | > 2,5 TeV, > 1 TeV | 100 % |
| y_t | 0,891, peso del top 1 | ≥ 0,4 | 100 % |
| charm/top, up/top | 5,5e-4; 1,7e-7 | 3,6e-3; 7e-6 | 91,5 % |
| bottom/top | 0,011 | 0,016 (tan β libre) | 100 % |
| tau/bottom | 0,12 (0,06–0,25) | ≈ 0,6 | 68,5 % |
| strange/bottom, down/bottom | 0,21; 4e-8 | 0,02; 1e-3 | fuera de las 13 |
| mu/tau, e/tau | 8e-12; 2e-23 | 0,06; 3e-4 | fuera de las 13 |
| Neutrinos | Dirac 310 eV (165–466); 3 singletes N sin masa de Majorana hasta 5 vevs | 0,03–0,5 eV | 0 % |

- Protón dimensión 6: el triplete par más ligero pesa unos 2e11 GeV; operadores directos QQQL y uude: 0. En 8 sorteos mirados uno a uno, dimensión 5 y 6 pasan a la vez sin tocar nada en 5; en los otros 3 hay que subir tres tripletes a 2e16 GeV (tres números elegidos más).
- Neutrinos, mecanismo: los tres N no reciben masa de Majorana a los órdenes calculados, así que el neutrino es de Dirac con Yukawa demasiado grande (310 eV). Con balancín sobre los N que sí tienen masa (el más ligero 2e10 GeV) saldría ν3 = 1,4e-3 eV, pero no es lo que da el punto.
- μ: una sola entrada de la matriz de Higgs; anularla pide un factor 0 (nunca entre 1/3 y 3, 20 de 20 sorteos), así que no se puede afinar con un número "natural". Aquí no hace falta: ya es ≤ m_S.
- Fuerzas con masas elegidas y m_S el que pide el protón (4e10–2,5e11 GeV), 8 sorteos: hacen falta 3 masas en 7 y 2 en 1. Casi siempre hay que BAJAR la pareja Q de 6e16 a unos 1e11 GeV, más el octete y W3 (o una d) 2 a 5 décadas: es una cancelación, no un retoque. Con el m_S que más conviene a las fuerzas bastan octete y W3 (2 números), pero ese m_S no se comprobó contra el protón.
- Rango de la matriz up: 3 desde 4 vevs (0,891; 9e-4; 9e-8).

## 4. Descenso conjunto por el conjunto plano

Coste = suma de distancias en décadas a cada umbral, mediana de 12 sorteos fijos; cada final certificado (`data/chosen_551d_descent.jsonl`).

| Arranque (grado 7) | Coste inicial → final | V final | Queda |
|---|---|---|---|
| sorteo 1001, cero 0 | 21,6 → 6,2 | 6,4e-69 | dimensión 6 (+5,9), neutrinos |
| sorteo 1001, cero "moved 2" | → 10,2 | 1,3e-69 | dimensión 6 (+12,8), neutrinos |
| sorteo 1002, cero 0 | → 1,92 → **1,43** | 2,7e-69 | solo neutrinos (1,39) |

El último, en su segunda tanda, se movió 0,03 en 86 pasos aceptados de 96 y paró tras cuatro intentos sin mejora. Direcciones planas reales no gauge en el punto: 22.

## 5. Cuenta final y comparación

**Mejor punto certificado (grado 7): M = 11 de 13 en el 39,5 % de los sorteos (10 de 13 en la mediana; 12 de 13 nunca).** Puntos 1 y 2 (grupo y familias) son estructurales.

**N elegidos:** 3 comunes (acoplo de cuerdas, m_S, ajuste electrodébil) + 3 masas de pareja (Q, octete, W3 o una d) = **6**; 5 en la lectura laxa (octete y W3, m_S propio de las fuerzas). Si se cuenta cada dirección plana que usó el descenso: +22 = **28**. Además, no contados como números pero sí supuestos: el sorteo de los coeficientes de grado 5–7 (semilla 1, alto 1002, el mejor de tres).

**Fallos y su naturaleza:**

| Fallo | Naturaleza |
|---|---|
| Neutrinos (310 eV) | del punto y del orden: masas de Majorana de N no calculadas a orden más alto; no es experimental contra el modelo ni matemático |
| Dimensión 6 (pasa en 63,5 %) | del punto y del sorteo |
| tau/bottom (68,5 %) | del sorteo |
| El punto no existe a grado 8 con todas las parejas masivas | del corte de W: resultado de la búsqueda hecha, no una prueba |
| Fuera de las 13: muón, electrón y down casi sin masa, charm 7 veces bajo | del punto (rango de las matrices al orden calculado) |

Ningún fallo es experimental en firme ni matemático: no hay motivo para apartar.

| | 551D40AD725A, carácter 39 | B565D9970A05, clase 18 |
|---|---|---|
| Grado certificado | 7 (a 8: una pareja d sin masa; a 10: ≥ 2) | 10 (V < 1e-56) |
| Coeficientes exactos | cúbicos y cuárticos | cúbicos y cuárticos |
| M de 13 | 11 en 39,5 % (10 en mediana) | 11 (lectura libre, punto 1); 10 estricta |
| N elegidos | 6 (5 laxa); 28 con direcciones planas | 8 (libre); 5 sin fijar el protón; 7–8 estricta. Su punto de descenso (b565-descent) es otro: 6 de 12 con 40 módulos reales elegidos |
| Fallan | neutrinos | up/top (5e-14), neutrinos (8e-4 eV) |
| μ | 3,5e10 GeV, no afinable, no hace falta | (ver chosen-review) |
| W → −W | no | — |

Los datos de B565 vienen de `reports/chosen-review.md` y `reports/b565-degree9.md`; no se recalcularon aquí.

## 6. Estado de cada afirmación

- Reproducción de R7326 y que su W era todo aleatorio: numérico.
- Coeficientes cúbicos y cuárticos exactos: numérico, con identidad gauge como control; un solo código.
- Ceros a grado 6, 7, 8, 9 y 10: numérico, certificados a 113 bits y comprobados con `check` los 16 guardados.
- "No continúa a grado 10 con todas las parejas masivas": numérico, resultado negativo de una búsqueda limitada; **no** es una imposibilidad.
- Cuenta de 11 de 13: numérico sobre 200 sorteos; fuerzas con umbrales de cuerda de otro contenido y Kähler canónico: heurístico.
- Mecanismo de neutrinos: heurístico (órdenes más altos sin calcular).

## 7. Límites

Un solo código. Una semilla (1) y tres sorteos de los grados altos (1000–1002), el punto bueno solo en 1002. Reglas de ceros no aplicadas a 551D (algunos coeficientes sorteados pueden ser cero exacto). Kähler canónico, vevs hasta 0,32 en unidades de cuerda. Umbrales de las fuerzas heredados. "Sin masa" significa al orden consistente del corte. El descenso paró por intentos fallidos, no por mínimo demostrado. El `greedy` terminó dos veces con excepción numérica tras escribir sus ceros.

## 8. Títulos propuestos para el registro (solo propuestas)

- R7610: The stored degree-6 point of 551D40AD725A (R7326) is a zero only of a fully random W, not of W with the exact cubic and quartic coefficients.
- R7611: Exact cubic and quartic couplings of 551D40AD725A with gauge-identity control (371 cubic, 651 quartic).
- R7612: 551D40AD725A has no W → −W symmetry (rerun), 4 of 50 models of case 17 have one.
- R7613: Certified zeros of 551D40AD725A character 39 with the exact W at degrees 6, 7, 8, 9 and 10 (one draw).
- R7614: No certified degree-10 zero with all extra pairs massive was found for 551D40AD725A (limited search, not an impossibility).
- R7615: Certified degree-7 point of 551D40AD725A passing 11 of 13 checks in 39.5 % of draws with 6 chosen numbers; neutrinos fail.
- R7616: Joint descent on the flat set of 551D40AD725A at degree 7, cost 21.6 to 1.43, every end certified.
- R7617: The degree-7 point of R7615 loses one d-type pair mass at degree 8 and four or more at degree 9.
- R7618: μ of 551D40AD725A at the degree-7 point is a single entry and cannot be tuned by a factor between 1/3 and 3.
- R7619: Comparison table 551D40AD725A against B565D9970A05 class 18 (chosen against reproduced).

## 9. Siguiente paso exacto

Aplicar las reglas de ceros (`twist_phase`, `b565_descent_zeros`) a los monomios de grado 5 a 10 de 551D, rehacer la tabla `X10.pkl` con los ceros exactos y repetir `chosen_551d_descent.py climb` desde `cert_degree7_best` a grado 8, 9 y 10 con al menos tres sorteos; en paralelo, calcular las masas de Majorana de los tres N a 6 y 7 vevs. Un segundo código debe repetir `check` y la cuenta antes de cualquier ascenso.

## 10. Cómo repetirlo

Desde `agents/opus-5.5-high/scripts`, con `PYTHONPATH=../../../src:.`: `chosen_551d_couplings.py` (campos y cuárticos); `b565_walk.py table ../data/chosen_551d_class.json 0 T10.pkl 10 8 7 6 6` y `b565_top_rule_walk.exact` con `FILE = chosen_551d_quartic.json` (tabla X10.pkl, 3 MB, regenerable); `chosen_551d_solve.py six|cont`; `chosen_551d_descent.py scan|greedy|supports|descend|count|rank|climb|store|store_old`; `b565_degree9_check.py check <certificado>`.


# Criterios, escritos y subidos antes de calcular

**Leído antes de escribirlos.** `reports/local-tuned-higgs.md` (sección 5, R7326), `reports/chosen-review.md` (la cuenta de 13 y sus reglas), `reports/551d-su3.md` (regla W → −W), `reports/b565-degree9.md` (formato `check`, continuación de grado, orden consistente), `scripts/tuned_higgs_551d.py`. No se ha lanzado ningún cálculo.

**Punto de partida.** El punto de R7326: 551D40AD725A, paridad de materia, carácter 39, conjunto de `data/a2cubed_filters_walks2.json`, W hasta grado 6, semilla del paseo.

**Certificado.** Un punto solo se informa si, con 113 bits (`sharp` y `fine` de `su3_551d_walk.py`), V < 1e-50, cada ecuación F y D queda por debajo de 1e-9 de la suma de los módulos de sus términos, y están rotos todos los U(1) y todos los generadores ocultos que el conjunto pretende romper. Las masas se cuentan a orden consistente con W (masas con ≤ k−2 vevs, Yukawas con ≤ k−3, cuatro campos con ≤ k−4 a grado k) y una masa cuenta si pasa de 1e-12 y de 10 √V. Lo que no cumpla esto se llama «sin certificar» y no entra en la cuenta final.

**Continuación 6 → 10.** Grado a grado (7, 8, 9, 10), con al menos tres sorteos de los coeficientes nuevos y al menos seis arranques por sorteo y grado (el punto, el punto con campos apagados encendidos a 1e-5–1e-3, y puntos movidos por el conjunto plano). «Sigue» si hay un cero certificado a grado 10 a menos de 0,05 (mayor cambio de un vev) del de grado 6 o con el mismo soporte salvo campos con vev < 1e-3. Si no sigue, se da el más cercano certificado a grado 10 y su distancia. Si no aparece ninguno a grado 10 se informa el mayor grado alcanzado; eso es «no encontrado», no «obstruido». Obstruido solo con una ecuación de un solo término (exacto).

**Coeficientes.** Exactos: los cúbicos y los cuárticos que dé el método de `higher_couplings` con la fase de `twist_phase` (los que ese método cubre; se dice cuántos de cuántos). Todo lo demás al azar con módulo entre 1/3 y 3 y fase libre, y se dice. Si poner los exactos mueve el punto, se resuelve otra vez y se certifica.

**Las 13 cosas medidas** (lista de `chosen-review`, sin cambios) y su umbral:
1. grupo SU(3) × SU(2) × U(1) sin romper, nada más sin romper que afecte a la materia ligera, tres familias netas;
2. cargas eléctricas enteras en todo estado sin color;
3. un solo par H_u, H_d ligero: μ ≤ m_S (el m_S que se use en 4 a 7). Si μ sale mayor y hay que cancelarla, pasa pero suma 1 a N;
4 y 5. las dos relaciones entre las tres intensidades: fallo ≤ 0,5 en 1/α, un lazo con el desplazamiento de dos lazos, umbrales de cuerda sin cambiar (se dice de qué contenido son);
6. protón, dimensión 5 (QQQL y uude, directos y por intercambio de tripletes, separados por sabor: el canal con u, d, s): ritmo ≤ límite con el mismo m_S que las fuerzas;
7. protón, dimensión 6 (tripletes de color escalares y bosones pesados): ritmo ≤ límite;
8. todos los pares extra con masa: con color > 2,5 TeV, sin color > 1 TeV;
9. top: y_t(M_s) ≥ 0,4 con el peso real del H_u ligero;
10. tres quarks up con masa: charm/top ≤ 0,03 y up/top entre 1e-7 y 1e-3 (medido: unos 7e-6 a alta energía; se admite un factor 100);
11. bottom/top entre 1e-3 y 0,1 (si no, se da el tan β necesario y pasa si tan β ≤ 60);
12. tau/bottom entre 0,1 y 10;
13. tres neutrinos ligeros: el más pesado entre 0,03 y 0,5 eV, ningún otro estado neutro ligero que se mezcle con ellos por encima de 0,1. Se dice el mecanismo (Majorana por singletes pesados, Dirac, operador de Weinberg).
Se dan además, sin contar en M: charm/top y up/top por separado, strange/bottom, down/bottom, mu/tau, e/tau, y el tamaño de las mezclas si sale.

**Sorteos.** Al menos 100 sorteos de los coeficientes no exactos por punto. Para cada cosa, fracción de sorteos que pasa; M del punto = el mayor número de cosas que pasan a la vez en al menos el 5 % de los sorteos (y se da también con el 50 %). Una cosa no calculada no cuenta como pasada.

**N (números elegidos).** Tres comunes: acoplo de la cuerda, m_S y el ajuste de la escala electrodébil. Más: cada masa de par puesta a mano (lectura libre: cualquier valor; lectura estricta: hasta diez veces la calculada; se dan las dos), μ si se cancela, cada dirección plana cuyo vev se elige *para* pasar una cosa (un descenso con d metas activas cuenta d, como mucho el número de direcciones planas), y cada coeficiente no exacto que haya que fijar a un valor especial (fuera del intervalo 1/3 a 3 o con cancelación de más de un factor 10). Las elecciones discretas (contenido, carácter, conjunto) se anotan aparte.

**Fuerzas, dos columnas.** (a) con las masas de los pares calculadas en el punto; (b) con masas elegidas, el menor número que deja el fallo ≤ 0,5, en las dos lecturas. m_S libre entre 1e3 y 1e12 GeV, y aparte restringido a lo que pida el protón.

**Descenso conjunto.** Coste = suma, sobre las cosas 3 a 13 que fallen, de la distancia al umbral en unidades logarítmicas (en 1/α para las fuerzas), mediana de 12 sorteos fijos. Gradiente por diferencias proyectado sobre las direcciones planas, resolviendo otra vez en cada paso; no se acepta un paso que pierda el top, una masa o suba un vev por encima de 0,6. Al menos 3 arranques. Cada punto que se informe, certificado como arriba.

**Naturaleza de cada fallo.** *Experimental*: la cosa falla en todo punto certificado alcanzado y además hay un argumento exacto (regla de selección, rango genérico) de que no puede pasar en el conjunto. *Matemático*: inconsistencia (el punto no es un cero, serie fuera de control con vevs > 0,6, obstrucción de un término). *Del punto*: el rango genérico o la cota con masas libres lo permiten y la cantidad se mueve por el conjunto plano. Sin argumento exacto, un fallo se llama «del punto, no resuelto».

**Veredicto.** *Candidato*: un punto certificado a grado 10 pasa las 13 en al menos el 5 % de los sorteos (pide un segundo código). *Abierto*: hay punto certificado, falla alguna cosa y ninguna es experimental ni matemática en el sentido de arriba. *Apartado*: solo con un fallo experimental o matemático demostrado. «No encontrado» no es «imposible».

**Comparación.** Una tabla con B565D9970A05 clase 18 (números de `chosen-review` y `b565-degree9`, sin recalcular salvo que se diga).

**Límites conocidos de antemano.** Un código, un autor; coeficientes de grado ≥ 5 al azar; umbrales de cuerda de otro contenido; métrica de Kähler canónica; supersimetría rota a mano con m_S. Un proceso, nice 10, ≤ 2,5 GB.
