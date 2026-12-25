# Coeficientes exactos de grado 5 y superior (clase A₂³, B565D9970A05 clase 18)

`opus-5.5-high` (Fable 5.2), tarea exact-higher, 25 de diciembre de 2026. IDs propuestos R7620-R7629 (solo propuestas). Sin PR.
El informe se escribe encima de esta línea al acabar. Lo de abajo son los criterios, subidos antes de calcular.

# Criterios, escritos y subidos antes de calcular

**Leído antes.** Informes `twist-phase.md`, `higher-couplings.md`, `b565-descent.md` (@ 759bc831) y el código `higher_couplings_{algebra,amplitude,exchange,five}.py`, `twist_phase.py`, `twist_phase_run.py`. No se ha calculado nada.
Un solo código y un solo autor en todo lo que sigue, salvo donde se diga.

## 1. El signo (control (d) de twist-phase)

**Montaje.** Amplitud ψ_i ψ̄_i φ_j φ̄_j con i, j campos de giro, cosida con `twist_phase.Four.blocks` (misma fórmula, misma κ, sin tocar nada). Estados conjugados definidos igual para campos E y T:
el bosón conjugado es el ket |K0 − a> con la fase que hace su función de dos puntos con |a> igual a +1 (para T, la fase −κ(K0 − a); para E, el cociclo);
el fermión conjugado es la supercarga de la otra quiralidad actuando por la izquierda sobre ese ket; el bosón conjugado en imagen 0 es solo su parte k·ψ (operador de la red por la izquierda).
El residuo del polo sin masa se lee del coeficiente principal del canal en que φ̄_j y φ_j (o ψ_i y ψ̄_i) se juntan: no hace falta integrar.
**Prueba.** R = c · Q_i·Q_j con Q las cargas pares bajo N. La constante c (signo y módulo) se mide en pares E con el programa ya existente y las mismas definiciones de conjugado (sin el signo libre `sg` que `higher_couplings_exchange.py` absorbe).
* *Pasa* si (i) c es la misma en todos los pares E probados (≥ 20, con Q_i·Q_j de los dos signos); (ii) en todos los pares T probados (≥ 20, incluidos i = j y Q_i·Q_j de los dos signos) R/(Q_i·Q_j) = c con error < 1e-6;
  (iii) el resultado no cambia al poner en el canal cosido el par de fermiones en vez del de bosones.
* *Sensibilidad:* cambiar ρ en 1/2 debe cambiar el signo en los pares T (si no lo cambia, la prueba no ve lo que tiene que ver y se dice).
* **Veredicto «fijado»:** (i)-(iii) pasan en E16B8B00F3E2 (o en el contenido en que haya cuárticos de cuatro T no nulos y se pueda montar). **«Queda libre»:** se dice exactamente qué signo y por qué. Si los estados conjugados no caen en el módulo que maneja el código, se dice y no se fuerza.
* Se cuenta toda regla o convención probada. No se ajusta ningún signo mirando el resultado en los pares T: las convenciones se fijan en los pares E.
**Contenido 2 directo.** Los 18 monomios no nulos que faltan, al menos un reparto cada uno, contra la ruta algebraica (tolerancia 1e-5 relativa). Tope 45 minutos de máquina; se dice cuántos entraron.

## 2. Estructura

Conjetura a probar (C): todo coeficiente de árbol de grado k en el punto racional es (signo) · Λ^(k−3) · 2^(n/6) · r con r racional de numerador y denominador pequeños (r = 1 a grado 4), o una suma corta de tales.
* **Datos:** todos los valores exactos que hay: cuárticos de los contenidos 28, 2, E16B8B00F3E2 y B565D9970A05, quintos sin T del 28 (392) y los que se calculen aquí. Para cada uno: n = 6·log2(|valor|/Λ^(k−3)); «cumple» si dista de un entero menos de 1e-4 (cuárticos) o 1e-5 (quintos exactos), con r en {1, 3/4, 1/2, 3/2, …} declarado. Los Monte Carlo no prueban nada sobre (C) y no se usan.
* **Lo que se intenta demostrar** (y se etiqueta `symbolic` solo si queda escrito paso a paso): (a) cuárticos sin T: cada pieza es un cociente de funciones Gamma de tercios y sextos; con la fórmula de duplicación eso es Λ por 2^(m/3) por un racional; (b) con dos T: lo mismo en la cubierta, con ₂F₁(−1); (c) con cuatro T: la suma de red.
  Para cada caso: fórmula de n a partir de datos de la red (normas de las partes impares, número de campos movidos por N, exponentes), **ajustada sobre la mitad de los datos y probada sobre la otra mitad** (reparto por paridad del índice del monomio en la lista ordenada). *Pasa* si acierta todos los no nulos de la mitad de prueba; si falla alguno, se da la tasa y no se llama regla.
* **Factorización:** si un coeficiente de grado 5 o 6 queda determinado por polos (sin masa y masivos) de productos de cúbicos y cuárticos. Para amplitudes de campos todos quirales no hay polo sin masa a momento cero; se dice si esto deja o no un término de contacto libre. Sin demostración, es `heuristic`.
* **Regla de ceros con campos E:** se comprueba contra los quintos exactos sin T del 28 (176 ceros) y del B565: ceros que ve, falsos, no vistos. Es su primer control con integración.
* (C) se da por **refutada** si un solo valor exacto (error < 1e-6) no cumple con ningún r de la lista; por **sostenida a grado k** si todos cumplen, siempre como ajuste numérico salvo lo demostrado.

## 3. Coeficientes de B565D9970A05 clase 18

Tabla `z18.pkl` de b565-descent (74 campos; W hasta grado 10). Orden de importancia: (1) los 10 términos de grado 5 de W; (2) los 146 de grado 6 de W que la regla no anula; (3) términos de masa y Yukawa de grado total 5 y 6 por el peso con que entran en las cantidades de los doce puntos en el mejor punto (derivada logarítmica de cada cantidad respecto del coeficiente, calculada antes de sustituir nada), hasta donde llegue el tiempo.
* Sin T, grado 5: forma cerrada (`higher_couplings_five.Five`), dos ordenaciones, acuerdo < 1e-6 → «exacto». Con dos T o grado 6: Monte Carlo (`higher_couplings_mc.best`), dos semillas y, si existen, dos repartos de imagen; «exacto hasta error e» con e la mayor de la dispersión y el error estadístico; se pone en la tabla solo si e < 10 % o si |valor| + 3e < 0,05 (cero). Lo demás sigue al azar y se cuenta.
* Controles: identidad gauge de los quintos con los generadores del contenido (violación < 1e-6 para los exactos; para los Monte Carlo, compatible con su error), independencia de imagen/ordenación; cruce donde haya suma de red. Lo que no se haga se dice.
* Se da la cuenta de los 23 321 monomios: exactos, exactos hasta error, cero (por regla / por integración), estructuralmente determinados (solo si la sección 2 da una regla que pasa su prueba), al azar.

## 4. Reevaluación (sin búsqueda nueva)

Con `b565_descent.py` (seguimiento `carry`/`cross`, certificado en 113 bits con `sharp` + `fine`): el mejor punto certificado (columna 1) y el vacío de grado 10 (B) se llevan de la tabla del sorteo 2000 a la tabla con los coeficientes nuevos, en los sorteos 2000, 2001 y 2002 de lo que queda al azar. Cuenta como vacío solo con V < 1e-50, residuos relativos < 1e-9, 24 de 24 generadores ocultos. Si el punto se mueve se sigue; si no se llega a un cero se dice.
* Los doce puntos con los umbrales de b565-descent §2, sin cambios, seis sorteos de masas.
* **Dependencia del sorteo:** para cada cantidad, el rango (máx − mín) en décadas entre los tres sorteos de W, antes y después de poner los coeficientes nuevos. «Mejora» si el rango baja a menos de la mitad; «no cambia» si no. Con tres sorteos es una indicación, no una medida.
* Cuenta «números elegidos contra cantidades reproducidas» en cada punto.

## 5. Qué no se hará

Ninguna búsqueda nueva de vacíos, ningún descenso. Nada de género 2 (seis T). Si el tiempo (cuatro horas) no llega a la sección 4, se dice hasta dónde se llegó. Un proceso, `nice -n 10`, < 2,5 GB, sin subagentes, sin pytest ni Lean.
