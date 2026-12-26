# E62FC0CF2572: un conjunto de vevs con todo a la vez, hasta grado 8

`opus-5.5-high`, tarea e62f-set, 2026-12-25. IDs R7450 a R7459, solo propuestas.

# Corrección (después de `e62f-check`)

**El punto de grado 8 no tiene todas las masas si se cuentan al mismo orden que W.** `e62f-check` (R7542) tiene razón y mis datos lo confirman. Un término de masa con k vevs es un término de W de grado k + 2, y uno de Yukawa, de grado k + 3. Yo resolví F con W hasta grado 8 y conté masas y Yukawas hasta 8 vevs, es decir, grado 10 y 11. El criterio lo decía así, pero mezclaba órdenes.

| Grado total | pares d con masa | par e17 | up | down | leptones (con el e extra) |
|---|---|---|---|---|---|
| 8 (coherente con F) | 4 de 6 | no | 1 | 2 | 3 de 4 |
| 9 | 5 de 6 | sí | 2 | 3 | 3 de 4 |
| 10 | 6 de 6 | sí | 2 | 3 | 4 de 4 |
| 8 vevs en todo (lo publicado) | 6 de 6 | sí | 3 | 3 | 4 de 4 |

`e62f-check` da rango 2 para up con 6 vevs; con grado total 8 son 5 vevs y sale 1. F = D = 0 a grado 8, D exacto y la ausencia de μ se mantienen. **R7450 y R7451 quedan corregidas abajo.** Las búsquedas negativas no cambian: pedían menos de lo que pide la cuenta coherente.

# Resultado

**SÍ hasta grado 8 de W y 8 vevs; no más allá.** En el carácter 18 (clase de 58 campos) hay un conjunto de 37 vevs que cumple los seis puntos del criterio. F = D = 0 está resuelto con coeficientes genéricos y V = 3·10⁻¹⁴⁰ (90 cifras). **A 9 vevs el mismo conjunto falla:** aparece un término de W con todos sus campos encendidos. No es, por tanto, un vacío a todo orden. Una segunda búsqueda, que exige todos los monomios de W apagados a todo orden, termina sin ningún conjunto (segunda parte).

**El conjunto:** 0.0 0.1 2.0 4.0 7.2 8.0 9.1 13.0 16.0 26.0 31.0 40.0 41.0 44.0 45.0 46.0 49.0 52.2 53.0 56.0 56.2 56.5 58.0 59.0 61.0 70.0 73.2 74.0 75.0 98.2 98.4 102.0 109.0 109.3 109.5 111.0 113.0 (multiplete.componente).

| Punto del criterio | Resultado | Estado |
|---|---|---|
| 1. Solo campos invariantes Z₃ | sí, por construcción | exacto |
| 2. D = 0 | solución positiva en fracciones en las 22 direcciones de carga; las partes de raíz se anulan en el punto numérico; 14 cargas y 8 vectores de raíz ocultos rotos (22 de 22); 40.0 y 41.0 encendidos, para las raíces con hipercarga | exacto (cargas), numérico (raíces) |
| 3. Pares extra | todos con masa; el único par de dobletes ligero es el de Higgs | numérico, 90 cifras |
| 4. Up, down, leptones | rango 3 los tres, con un producto explícito por entrada | numérico; productos exactos |
| 5. Sin μ | valor singular 10⁻⁹², cero hasta 8 vevs; primer μ permitido a 9 vevs | exacto por reglas; numérico |
| 6. F fuerte, W a grado 8 | A vacío; 19 ecuaciones, 18 independientes, las 18 resolubles | reglas exactas; rango numérico |

**Dos puntos (dos juegos de coeficientes aleatorios):**

| | juego 0 | juego 1 |
|---|---|---|
| V | 3·10⁻¹⁴⁰ | < 10⁻¹³⁰ |
| mayor \|x\| (unidades de cuerda) | 0,75 | 0,92 |
| menor \|x\| del conjunto | 1,1·10⁻⁴ | 5·10⁻⁴ |
| menor masa de los pares d | 3·10⁻¹¹ | 8·10⁻⁹ |
| up | 12; 0,29; 0,006 | 12; 0,53; 0,010 |
| parte de H_u en el campo 21 (top cúbico) | 0,11 | 0,05 |

Los números son «para coeficientes genéricos»: no son predicciones de masas.

# Lo que limita el resultado

1. **Falla a 9 vevs.** El término 9.1·31·40·41·44·58·73.2·98.2·111 está permitido y todo encendido. Pasa todas mis reglas, también la de W → −W; no he calculado su coeficiente. A grado 9 hay siete términos encendidos y no pueden compensarse (segunda parte).
2. **Los vevs son grandes.** Con W cortado en grado 6 no hay ningún conjunto en las tres clases (tabla de abajo). F = 0 necesita términos de grado 7 u 8, que han de pesar tanto como los bajos. El menor de los máximos hallados es |x| = 0,75, con minutos de búsqueda y sin prueba de que sea el mínimo. La serie en vevs no está bajo control.
3. **El H_u ligero es una mezcla.** El criterio pedía «el H_u del top cúbico». Aquí es una combinación de 21, que tiene top cúbico, y 83, que no. Lo cuento como cumplido porque contiene 21; con la lectura estricta (H_u = 21 puro) no lo está.
4. **Un par d muy ligero** (3·10⁻¹¹ y 8·10⁻⁹). No es cero, pero puede ser peligroso. No he mirado desintegración del protón ni acoplamientos.
5. El conjunto usa varias componentes de un mismo multiplete oculto (0, 56, 98, 109). Con una sola por multiplete no sale nada en grado 7.

# Las otras clases

Árbol completo, W → −W incluida, masas y Yukawas hasta 8 vevs, varias componentes por multiplete permitidas.

| Clase | grado 6 | grado 7 | grado 8 |
|---|---|---|---|
| 58 campos (carácter 18) | imposible (523 347 nudos) | hay un conjunto que pasa las reglas; no resuelto | **pasa y está resuelto** |
| 54 campos (carácter 22) | imposible | imposible | imposible |
| 50 campos (carácter 24) | imposible (7143) | imposible (45 467) | imposible (350 713) |

En la clase de 54 el motivo es corto: el par eb18 × e17 solo tenía cinco términos de masa hasta 8 vevs y W → −W prohíbe los cinco.
«Imposible» usa reglas en enteros, rangos genéricos y D = 0 en coma flotante, y supone que todo término permitido tiene coeficiente no nulo. No cubre puntos no genéricos dentro del toro de un conjunto (ecuaciones con rango menor del habitual). He calculado un representante por clase; no he comprobado la igualdad término a término de los otros cinco.

# La regla W → −W

Se aplica a este contenido aunque no por construcción: medio giro de un plano derecho combinado con un cambio de dos factores SU(3) (exacto en la red). Las 169 constantes cúbicas exactas y 446 de las 449 cuárticas la cumplen sin excepción; los controles alterados fallan. Las 3 cuárticas con cuatro campos de giro no se han mirado.

- En W de campos neutros hasta grado 8 no prohíbe ningún término.
- En las matrices sí: quita 162, 144 y 94 términos (caracteres 18, 22 y 24).
- **Cambia un resultado:** sin ella, la clase de 50 daba un conjunto a grado 8. Con ella, ninguno.

# Controles

- Código propio, sin importar el programa conjunto. El carácter 18 da 1032 términos F a grado 6 y 55 ecuaciones, igual que sus controles.
- Todos los términos de matriz hasta orden 4 en campos (54 en las tres clases) están en la lista exacta del otro motor.
- Tensores ocultos: dos métodos coinciden en 600 productos.
- W es invariante bajo la raíz oculta que queda entre los campos neutros (10⁻¹⁵).
- Mi primera cuenta de ecuaciones trataba como independientes coeficientes ligados por el grupo oculto y dejaba pasar conjuntos falsos: 4 en la clase de 50 a grado 8. La cuenta final los rechaza.

# Otros datos

- L H_u N aparece desde orden 0 (N 95.0) y 1 vev (30.0, 66.0, 112.0); otros 15 campos N desde 4 a 6 vevs. No he calculado masas de neutrinos.
- La búsqueda anterior sin Z₃ (`zero-scan`) descontaba dos veces el par L comido: pedía rango 2 en vez de 3 en ese bloque. No he rehecho su búsqueda.

# Lo que no se muestra

Un vacío a todo orden; el coeficiente real de ningún término de grado mayor que 4; que los vevs puedan ser pequeños; tamaños reales de masas, estabilidad de módulos, otras torsiones ni dos lazos.

# Títulos propuestos para el registro

- R7450 (numerical, **corregida**): *E62FC0CF2572 has a set of 37 Z3-invariant vevs with D = 0, no mu to 8 vevs and the strong F condition with W cut at degree 8; masses and Yukawas are complete only if terms with up to 8 vevs (total degree 10 and 11) are counted. At total degree 8 two d pairs and one e pair are massless and up has rank 1.*
- R7451 (numerical): *F = D = 0 is solved on that set for two sets of generic coefficients with V < 1e-130; one light Higgs pair. (**Corregida**: "no other massless pair" holds only when mass terms with 8 vevs are counted, beyond the degree at which F = 0 is solved.)*
- R7452 (symbolic): *A term of W with nine vevs is fully on in that set, so it fails the strong F condition at degree 9.*
- R7453 (numerical): *With W cut at degree 6 no set exists in any of the three classes of surviving Z3 characters.*
- R7454 (numerical): *The classes with 54 and 50 invariant fields have no set up to degree 8 and 8 vevs.*
- R7455 (numerical): *E62FC0CF2572 has a half turn with W to -W; it forbids no neutral term up to degree 8 but removes mass and Yukawa terms.*

# Segunda parte: ningún término de W encendido a ningún orden

**No hay ningún conjunto así en la clase de 58 campos.** El árbol del carácter 18 termina: 303 837 nudos, 1356 s, ninguna hoja sin decidir (*numerical*). Usa las letras `C` y `Z`: F contada con todo el grupo oculto y ningún monomio de W encendido a ningún orden. Las clases de 54 y 50 ya daban «imposible» a grado 8 sin pedir esto último.

**Qué queda cerrado:** los conjuntos con **todos** los monomios de W apagados a todo orden, con F = 0 a grado 8, masas y Yukawas hasta 8 vevs, μ ausente hasta 8 vevs y coeficientes genéricos.

**Qué no queda cerrado:**
- Conjuntos con monomios encendidos que se compensan dentro de un invariante del grupo oculto, o con un A sin peso común. Este árbol no los mira. No he rehecho el árbol con invariantes: no es barato.
- Conjuntos que fallan en F a grado 8 y se arreglan con un término de grado 9 o más.
- Masas que solo aparecen con 9 vevs o más.
- Puntos no genéricos dentro del toro de un conjunto, y los otros cinco caracteres de cada clase, que no he comprobado.

**Cómo se decide «a ningún orden».** Las ramas se cierran solo con productos explícitos que pasan todas las reglas en enteros, W → −W incluida: 1155 productos, de 9 vevs en adelante. Para probar que no hay ninguno se usan las congruencias sobre el retículo de productos neutros del conjunto. En 600 conjuntos al azar (caracteres 18 y 24) esa prueba nunca declara libre un conjunto que tenga un término hasta grado 8. En coma flotante quedan los rangos genéricos, D = 0 y los programas lineales.

**La obstrucción de grado 9 del conjunto anterior no se puede anular** (*symbolic*, con W cortado en grado 9). Los siete términos encendidos a ese grado contienen todos 31·40·41·44·73.2 y son:

| Invariante oculto | Monomios encendidos |
|---|---|
| (9, 44, 56, 73, 98, 109) | 9.1·56.0·98.2·109.5, 9.1·56.0·98.4·109.3, 9.1·56.2·98.2·109.3, 9.1·56.5·98.2·109.0 |
| ε(44, 73, 98·9) · 58·111 | 9.1·58·98.2·111 |
| (7, 44, 56, 73, 109) · 102 | 7.2·56.0·102·109.3 |
| ε(44, 73, 109·8) · 58·102 | 8.0·58·102·109.3 |

1. El segundo invariante, el del término señalado antes, se reduce a un solo monomio en el conjunto. No puede ser cero con todos los campos encendidos.
2. Los siete vectores de exponentes son linealmente independientes. Σ c_t m_t e_t = 0 obliga a que cada c_t m_t sea cero. Así que las derivadas de W no se anulan a la vez, sean cuales sean los coeficientes, si alguno no es cero.
3. A grado 8 no hay ningún término encendido que pueda compensarlos. Con términos de grado 10 o más no lo he mirado.

Por tanto el punto de grado 8 no se extiende a grado 9 con los mismos 37 campos encendidos. Podría hacerlo un conjunto distinto.

**Pasos 2 y 3 (nuevo vacío y protón):** no se hacen, porque no hay conjunto nuevo.

**Títulos propuestos:**
- R7456 (numerical): *In the class of 58 invariant fields no set keeps every monomial of W off at all orders and passes F at degree 8, D = 0, all masses, rank-3 Yukawas and no mu to 8 vevs.*
- R7457 (symbolic): *On the 37-vev set of R7450 the seven terms of degree 9 have independent exponents, so dW = 0 has no solution with all 37 fields on and W cut at degree 9.*
- R7458 (symbolic): *A set of neutral fields has no term of W at any order if the congruences of the selection rules have no solution on the lattice of its neutral products.*
- R7459: sin usar.

# Cómo comprobar esto desde fuera

Basta el espectro publicado de E62FC0CF2572 (caso 13, orden 0, torsión 2) y reglas de selección propias. Los nombres multiplete.componente se traducen con `e62f_set_labels.py`. Afirmaciones mínimas que hay que recalcular con otro código:

1. **Carácter:** el índice 18 deja 58 componentes neutras invariantes; el 22, 54; el 24, 50.
2. **Listas:** términos de W de grado 3 a 8: 15, 30, 9, 138, 358, 510 (carácter 18); 11, 16, 33, 61, 122, 361 (22); 11, 16, 22, 33, 70, 205 (24).
3. **Conjunto de 37 vevs:** ningún término de W encendido hasta grado 8; 19 ecuaciones F, con el número de términos de `e62f_set_certificate.json`; 18 independientes y resolubles.
4. **D = 0:** las fracciones |v|² del mismo archivo, sumadas con las cargas, dan −Tr q en las 22 direcciones.
5. **Matrices:** el orden mínimo de cada entrada, en el mismo archivo; en H × L los ceros dejan rango 2 hasta 8 vevs.
6. **Punto numérico:** `e62f_set_points.jsonl` tiene los vevs con 30 cifras. Los coeficientes no están guardados: salen de la semilla y de mi base de invariantes. Otro código debe resolver F = D = 0 con los suyos.
7. **W → −W:** los cinco términos de masa de 18.0 × 17.0 a 8 vevs en el carácter 22 están prohibidos. Es lo único que cierra esa clase sin árbol.
8. **Grado 9:** exactamente los siete términos de la tabla, con rango 7.
9. **Árboles:** las negativas de grado 6 en las tres clases, de grado 8 en 22 y 24, y a todo orden en 18. Otro método (un programa entero, por ejemplo) vale más que repetir mi árbol.

# Siguiente paso exacto

Cambiar en el árbol del carácter 18 la condición «monomio apagado» por «invariante oculto nulo en el conjunto»: la letra `X` ya lo hace hasta grado 8 para los monomios con rivales. Falta contar juntas las ecuaciones de los campos encendidos y de los apagados en un punto donde esos invariantes se anulan.
# Archivos

`scripts/e62f_set_*.py`; `data/e62f_set_certificate.json` (fracciones, ecuaciones, un producto por entrada), `e62f_set_points.jsonl` (los dos puntos), `e62f_set_trees.jsonl`, `e62f_set_orders.jsonl`.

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

# Adenda al criterio (segunda parte), escrita y subida antes de calcular

Carácter 18 (58 campos). Todo lo del criterio anterior sigue igual, con estos cambios:

**A a todo orden.** Ningún término de W, de ningún grado, puede tener todos sus campos en el conjunto. Se decide por el semigrupo del conjunto, no por un corte:
- una rama se cierra solo con un término explícito que pase todas las reglas en enteros (sector, momento H, cargas, momento derecho, signos, tensor oculto, W → −W);
- un conjunto se acepta solo con una prueba de que no hay ninguno: un covector entero positivo en todas las cargas del conjunto (entonces no hay ningún monomio neutro), o la lista completa de generadores del semigrupo y su comprobación;
- si no hay ni término ni prueba, la hoja cuenta como «sin decidir».

**F.** Ecuaciones de W hasta grado 8, contadas con los coeficientes ligados por todo el grupo oculto. Las ecuaciones de los campos apagados a grado 9 o más no se piden, pero se dicen: qué campos ganarían una ecuación nueva.
**Masas, Yukawas y μ.** Hasta 8 vevs, con W → −W.

**Veredictos.**
- «Cerrada»: el árbol termina, sin conjuntos y sin hojas sin decidir. Vale para la clase de 58, coeficientes genéricos, masas hasta 8 vevs y F hasta grado 8.
- «Hay conjunto»: además F = D = 0 con V < 1e-50 y los pares sin masa contados con esa precisión.
- «Sin decidir»: lo demás, con nudos y tiempo.

**Enmienda, antes del cálculo largo** (solo había dos pruebas de tiempo, de 150 y 300 s, sin terminar). «Ningún término de W encendido» es suficiente, no necesario: varios monomios encendidos pueden formar un invariante del grupo oculto que se anule con sus derivadas. En otro contenido (B565D9970A05) hay puntos así hasta grado 8. Un A sin peso común también podría dar F = 0. Por tanto:
- un árbol vacío con la letra Z cierra solo los conjuntos con **todos** los monomios apagados, y se dirá así;
- se escribe el invariante oculto al que pertenece el término de grado 9 del conjunto anterior y se mira si puede anularse, con sus derivadas, sobre ese conjunto;
- usar invariantes en vez de monomios en el árbol, solo si es barato.

**|x|.** El menor máximo de |x| se da con el esfuerzo de búsqueda; no es una prueba de mínimo. «Pequeño» sería ≤ 0,3.

**Protón.** Solo con un conjunto nuevo que sobreviva a todo orden; el punto de grado 8 lo revisa otra sesión. Prohibido «por fases» quiere decir: la suma de fases Z₃ no es cero módulo 3, con W neutro. Se miran las dimensiones 4 (QdL, LLe, udd), QQQL, uude y el intercambio de cada triplete de color, empezando por el par d ligero. Se prueba para todos los campos de cada tipo que puedan formar parte de un estado ligero. Si las fases no lo prohíben, se da el orden mínimo en vevs.
