# E62FC0CF2572: ¿un solo conjunto de vevs con todo a la vez?

`opus-5.5-high`, tarea e62f-set, 2026-12-25. IDs R7450 a R7459, solo propuestas.

# Criterio de aceptación, escrito y subido antes de calcular

**Palabras.** «Vev»: valor de un campo neutro en el vacío. «Conjunto»: los campos encendidos. «Orden k»: término con k vevs. A: términos de W con todos sus campos encendidos. B(Z): términos de W lineales en un campo apagado Z y con lo demás encendido.

**Entrada, no hallazgo.** `wide2-filters` @ cac9249b: 18 de los 36 caracteres sin defecto, en tres clases de 6 (58, 54 y 50 campos invariantes). `zero-scan` @ 4cce6830: conjunto completo sin pedir la Z₃. `lean-fine` @ b9c2f419, sin comprobar: la Z₃ sobrevive a la rotura del SU(3) débil.
**La regla W → −W:** E62FC0CF2572 es el caso 13. No la tiene por construcción (casos 5, 6, 12, 20, 21); la prueba de red de `plane-exchange` da dos simetrías con W → −W que no conservan el marco del Modelo Estándar. Se mira primero si dan alguna regla sobre los términos de campos neutros; si la dan, entra en las listas.

**Código.** Reglas de selección propias a partir de las etiquetas crudas de cada campo (sector, momento H, momento derecho, partes impares, cargas). No se importa el programa conjunto; se compara después con sus controles (número de ecuaciones y términos F, y sus veredictos «infeasible» con la F débil). El espectro es el publicado, con dos motores.

**Un conjunto pasa (SÍ) si cumple a la vez:**
1. solo campos neutros invariantes bajo el carácter de orden 3 (B + L − 2Y, N neto 3);
2. D = 0 exacto en fracciones con el término de Fayet–Iliopoulos; todos los U(1) rotos; las raíces ocultas también (partes de raíz nulas y ninguna raíz sin romper); y todos los vectores rotos con hipercarga con masa y con la fase Z₃ de un campo que se puedan comer;
3. término de masa para cada par extra (descontados los comidos), con un producto explícito por entrada;
4. rango 3 en up, down y leptones, con productos explícitos y el H_u del top cúbico;
5. ese H_u sin término μ hasta el orden que alcance, como mínimo 8 vevs;
6. **condición F fuerte**, con W hasta grado 6 como mínimo y hasta 8 si cabe, con coeficientes genéricos: (a) A vacío, o los exponentes de A sin peso común (si hay un peso y·a = 1 para todo a, F = 0 obliga a W = 0 y no hay solución en el toro); (b) las ecuaciones de los campos apagados son compatibles: para toda familia J de ellas, las diferencias de exponentes de sus B(Z), módulo el espacio de A, generan dimensión ≥ |J| (teorema de Bernstein). Una ecuación con un solo término la viola siempre. Las ecuaciones ligadas por una raíz oculta rota cuentan una vez menos por raíz.

(6) contiene la condición fuerte de `triality-old` y es más estricta: aquella no contaba (b).

**Si uno pasa 1–6:** F = D = 0 numérico con coeficientes genéricos y V < 1e-30, y entonces masas, rangos y el orden de L H_u N. Sin ese paso el veredicto es «pasa las reglas», no «vacío».

**NO, por clase:** «imposible hasta n vevs» solo con una búsqueda completa (árbol o programa entero que termina), diciendo hasta qué grado de W y si es aritmética entera o coma flotante. Si no, «no encontrado», con tiempo y número de conjuntos probados. Un NO global exige las tres clases y los dos tops.
**SIN DECIDIR:** cualquier otra cosa.

**Clases.** Un representante por clase; antes compruebo que los 6 caracteres de cada clase se relacionan por reflexiones ocultas o tienen idéntica tabla de términos.

**No se mira:** otras torsiones, dos lazos, fuerzas, otros contenidos.
