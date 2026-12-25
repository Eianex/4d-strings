# E62FC0CF2572: un conjunto de vevs con todo a la vez, hasta grado 8

`opus-5.5-high`, tarea e62f-set, 2026-12-25. IDs R7450 a R7459, solo propuestas.

# Resultado

**SÍ hasta grado 8 de W y 8 vevs; no más allá.** En el carácter 18 (clase de 58 campos) hay un conjunto de 37 vevs que cumple los seis puntos del criterio. F = D = 0 está resuelto con coeficientes genéricos y V = 3·10⁻¹⁴⁰ (90 cifras). **A 9 vevs el mismo conjunto falla:** aparece un término de W con todos sus campos encendidos. No es, por tanto, un vacío a todo orden.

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

1. **Falla a 9 vevs.** El término 9.1·31·40·41·44·58·73.2·98.2·111 está permitido y todo encendido. Pasa todas mis reglas, también la de W → −W; no he calculado su coeficiente. Tampoco he mirado si a grado 9 otros términos ligados por el grupo oculto lo compensan: por el criterio literal, falla.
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

- R7450 (numerical): *E62FC0CF2572 has a set of 37 Z3-invariant vevs that passes D = 0, all masses, rank-3 Yukawas, no mu and the strong F condition with W cut at degree 8.*
- R7451 (numerical): *F = D = 0 is solved on that set for two sets of generic coefficients with V < 1e-130; one light Higgs pair and no other massless pair to 8 vevs.*
- R7452 (symbolic): *A term of W with nine vevs is fully on in that set, so it fails the strong F condition at degree 9.*
- R7453 (numerical): *With W cut at degree 6 no set exists in any of the three classes of surviving Z3 characters.*
- R7454 (numerical): *The classes with 54 and 50 invariant fields have no set up to degree 8 and 8 vevs.*
- R7455 (numerical): *E62FC0CF2572 has a half turn with W to -W; it forbids no neutral term up to degree 8 but removes mass and Yukawa terms.*
- R7456 a R7459: sin usar.

# Siguiente paso exacto

Repetir el árbol del carácter 18 a grado 8 con las letras `C` y `Z` (cuenta de F con todo el grupo y ningún término de W encendido a ningún orden) en `e62f_set_tree.py`. Si sale un conjunto, pasar `e62f_set_point.py` y bajar |x|. Si el árbol termina sin él, la clase de 58 queda cerrada a todo orden en W para la parte A, y con ella el contenido hasta 8 vevs en las masas.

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
