# SU(3)⁷: de la ruptura a un vacío

Tarea `su3-7-vacuum`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R7960 a R7969 (solo propuestas). Sin PR.

## Criterios (fijados antes de calcular)

Leído antes: `RULES.md`, los informes `su3-7-breaking.md` y `a2-11-build.md`, las secciones 200, 205, 207 y 215 a 221 de la nota y los programas `su3_7_*`.
Nada calculado con código. A mano, antes de escribir esto, he visto que las dos reglas de momento derecho que en la clase A₂³ se llaman
«conservación en el marco del desplazamiento» no se usaron en el informe anterior, y que podrían anular det E_i y P_iE_iF_i. Lo digo porque cambia W cúbico.

1. **Signos.** Los dos signos que se fijaron con anomalías se derivan de la función de partición Z(1, g) por transformaciones modulares
   (sumas de Gauss sobre I*/I), sin usar anomalías ni el motor. Si no salen los mismos, es lo primero del informe.
2. **Coeficientes cúbicos.** Exactos si salen de supersimetría N = 2 del orbifold por g³ o de campos libres; lo demás, «permitido». Un
   coeficiente cero cambia los ceros de F del informe anterior, y se dice.
3. **W.** Términos por contenido de bloques, con toda regla exacta; los invariantes no abelianos se cuentan con caracteres y se construyen con
   tensores. Coeficientes de grado ≥ 4 sorteados, módulo uniforme 0,5 a 1,5 (ley A) y logarítmico uniforme 1/3 a 3 (ley B).
4. **Vacío.** Cuenta solo con F = 0 en todas las componentes neutras, D = 0 en los 48 generadores que actúan, V < 10⁻⁵⁰ con ≥ 34 cifras, y grupo
   exacto SU(3)×SU(2)×U(1)_Y (más el oculto). «Continúa a grado k» = cero certificado de W cortado en k. «A todo orden» solo con una demostración
   por reglas de selección. Búsqueda sin éxito = «no encontrado».
5. **Masas** con orden consistente (masas con ≤ k − 2 vevs, Yukawas con ≤ k − 3), multiprecisión, sin masa si el valor singular es < 10⁻³⁵ del
   mayor de su matriz; Goldstones fuera.
6. **Trece comprobaciones** con la lista y los umbrales de `551d-chosen`: 1 grupo y tres familias; 2 cargas enteras; 3 μ ≤ m_S; 4-5 fuerzas con fallo ≤ 0,5
   en 1/α; 6, 7 protón de dimensión 5 y 6; 8 parejas extra > 2,5 TeV (color) y > 1 TeV; 9 y_t ≥ 0,4; 10 charm/top ≤ 0,03 y up/top en 10⁻⁷–10⁻³; 11 bottom/top en
   10⁻³–0,6; 12 tau/bottom en 0,1–10; 13 ν₃ en 0,03–0,5 eV sin otro neutro ligero que se mezcle. Aparte, sin sumar: las nueve masas cargadas y las dos diferencias
   de oscilación. Dos leyes, por sorteo. «N elegidos contra M reproducidas», con las direcciones planas ajustadas contadas.
7. Solo el experimento y la consistencia matemática excluyen. Presupuesto seis horas, un proceso.

## Criterios añadidos a mitad de la tarea (26 de diciembre, 14:35 UTC, tras las órdenes «sin ruleta» y «solo preguntas finitas»)

Sustituyen a los puntos 3, 4 y 6 de arriba en lo que chocan. Ningún coeficiente desconocido se sortea para buscar o ajustar un vacío. La búsqueda con
sorteo que ya estaba hecha se para y no cuenta. Escrito después de conocer los signos, los coeficientes cúbicos, las reglas exactas y que hay soportes
planos hasta grado 60; antes de tener los certificados de «todo grado» completos y de decidir P2 y P3.

- **P1. ¿Tiene el modelo un vacío supersimétrico exacto a todo orden de perturbación, sin usar ningún coeficiente desconocido, con el grupo exacto del
  Modelo Estándar en el sector que actúa?** Sí = un conjunto de campos S con certificado exacto (retículo o Farkas racional) de que ningún monomio con a lo
  sumo un campo fuera de S está permitido, más un punto D = 0 en ≥ 34 cifras con grupo de dimensión 12. No = demostración de que ningún S rompe del todo.
  Un sí quita la incógnita principal (los coeficientes); un no diría que todo vacío depende de números que no sabemos. Basta un caso; parada al tenerlo.
- **P2. ¿Puede un vacío así dar masa a todos los estados extra?** Lista finita: una pregunta por sector (Q, u, d, e, dobletes, octetes, triplete débil).
  Sí = S y los términos de masa con rango completo permitidos. No = un sector en el que ningún S plano permite el término; se demuestra a mano o con un programa entero que
  añade cortes hasta quedar sin solución (con el grado máximo dicho). Un no enseña que ese vacío exacto no es el nuestro sin un paso más
  (cancelación entre términos de F o rotura de supersimetría). Parada: una respuesta por sector, una hora de cálculo en total.
- **P3. ¿Hasta qué orden es exacto el punto especial del informe anterior?** Respuesta = primer grado con un término F permitido por las reglas exactas.
- **P4. ¿Qué fuerza la familia como triplete de un SU(3) gauge en las matrices de Yukawa?** Respuesta = forma exacta del primer invariante de cada una, para todo
  valor de los coeficientes; se dice si choca con c/t, s/b, μ/τ medidos.
- **Recuento.** «Reproducido» = sale para todo valor de los coeficientes desconocidos. Al lado, número de cantidades libres que quedan (direcciones planas incluidas).
