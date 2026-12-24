# Comprobación independiente de los modelos Z6-I × Z3 de tres familias y cargas enteras

`opus-5.5-high`, tarea a2cubed-check, 2026-12-24. Se comprueba `local-a2cubed`.

# Criterio de aceptación, escrito antes de calcular

**Qué tomo del autor:** la definición de cada modelo (bloques, código de pegado, ν, desplazamiento extra δ, h, s, torsión, marco
a, b, w, F). No uso su índice, su motor ni sus constantes de sector.

**Método propio.** Las rotaciones derechas de orden 3 se escriben como desplazamientos; queda una sola involución, izquierda y
derecha a la vez. Las fases de los 18 sectores salen de exigir covarianza modular en los 324 pares; no se ajustan al resultado.

1. **Control previo.** El programa da el espectro guardado de Z3 × Z6 A fila 6 (`local-z3xz6-check`): 294 componentes quirales,
   diferencia cero en las 14 cargas. Si no, no vale.
2. **Definición.** Γ(22, 6) par y autodual; ν la conserva; órdenes 6 y 3; ajuste de niveles en los 18 sectores; Z[g; h] cerrada bajo S y T.
3. **Un modelo pasa** si cumple todo:
   * multiplicidades enteras y no negativas en los 18 sectores; sin taquiones; exactamente un gravitino por helicidad;
   * vectores: raíces y neutros, en todos los sectores; el rango verdadero se da; ningún grupo mayor sin romper contiene a SU(3) × SU(2) × U(1)_Y;
   * neto 3 (Q, uᶜ, dᶜ, L, eᶜ) y nada más; niveles (2, 2, 10/3);
   * anomalías cúbicas no abelianas cero; las mixtas y la gravitatoria en la proporción de Green–Schwarz, con un solo U(1) anómalo; Y no anómalo;
   * cargas eléctricas enteras de todos los singletes de color sin masa, y para los masivos el argumento de red: F en I, F·h, F·s, F·χ enteros;
   * igual contenido neto que el autor para una de las tres torsiones. Si no, digo por qué.
4. **La noticia se sostiene** si pasan al menos dos modelos con contenidos distintos. Cae si falla el grupo, N, la integridad o el neto en los que mire.
   Solo vale para los que mire; el resto queda como índice del autor.
5. **Planitud D** solo si 4 sale bien: vevs de componentes neutras bajo SU(3) × SU(2) × U(1)_Y, con el término de Fayet–Iliopoulos de signo
   m² = +g²M_s²/(48π²) q Tr q. Positivo: solución racional exacta que deja solo ese grupo. Negativo: certificado de Farkas exacto.
   Se dice si las raíces ocultas no abelianas también tienen D = 0.
6. Fuerzas, F = 0 y Yukawas: no se tocan.
