# Hermanos de S5c: ¿hay alguno con top pesado, charm ligero y pocos sobrantes?

Tarea `siblings-top`, opus-5.5-high (Opus 5.6), empezada el 24 de diciembre de 2026. **En curso.** Sigue a [`susy-siblings.md`](susy-siblings.md).

## Reglas fijadas antes de calcular (24 de diciembre, primer commit)

«Orden n» es un término con n vevs. A es el conjunto de campos neutros con vev.

**Paso 1, los modelos (1,0), (3,7), (3,8), (4,1).** Para cada punto del toro con uno o más dobletes de θ² y θ⁴ sin triplete, cada paridad de materia de dos valores y cada paridad posible del par de Higgs, A **pasa** si cumple a la vez:

1. W sin ningún monomio en A, a todo orden. Versión débil, que se cuenta aparte: sin monomios hasta orden 12.
2. D = 0 con todo A encendido, y solo queda Y.
3. Las ecuaciones F tienen solución genérica (ninguna con un solo término, ningún circuito).
4. Queda ligero exactamente un par de Higgs. Los D–dᶜ pesan todos. Versión débil: queda ligero como mucho uno.
5. Top: el Yukawa del H_u ligero tiene una entrada de orden 2 o menos.
6. Sin inversión: ni el bottom ni el tau salen a un orden menor que el del top.
7. Charm: a ese mismo orden el rango de la matriz up es 1. Rango 2 se anota como «charm demasiado pesado» y no pasa.

Un «no» solo se da si la búsqueda recorre todos los conjuntos máximos sin W y ninguno cumple 2, 4 y 5 (las tres son condiciones que al añadir campos solo mejoran, salvo «un par ligero»). Los rangos son máximos, con coeficientes genéricos.

**Paso 2, criba de los 71 (los 60 sin construir y los construidos como control).** Datos de cada modelo, solo con cargas, momento H, sector y reglas gauge: n_t, el orden mínimo de Q uᶜ H_u; m_t, el rango de la matriz up a ese orden con un solo H_u; E, el número de pares de sobra de todo tipo en el punto genérico. **Orden de la lista, fijado aquí:**

1. primero los de m_t = 1, luego los de m_t = 2, luego los de 3;
2. dentro de cada grupo, menor n_t, con n_t = 0 y 1 en el mismo escalón, 2 después, y 3 o más al final;
3. dentro de cada escalón, menor E;
4. si empatan, primero los que tienen bottom y tau a orden n_t o mayor.

Se descarta de entrada n_t ≥ 3. La criba no usa las etiquetas de los puntos fijos, así que sus órdenes son cotas inferiores. Tiene que reproducir (1,0), (3,0) y la clase de S5c como cotas; si no, no vale.

**Paso 3.** Se construyen como mucho tres. (2,1) y (10,1) entran en la comparación. Los dos métodos de espectro tienen que coincidir estado a estado. Pasa el modelo que tenga un vacío con las condiciones 1 a 7.

**Paso 4.** Vectores sin masa = 14 de Cartan + los cargados. Si sobra alguno, el modelo queda en suspenso hasta rehacer las reglas.

**Paso 5.** Un superviviente pasa si las tres fuerzas encajan a un lazo con el contenido ligero real y un m_S entre 10⁴ GeV y 10¹² GeV, con menos de 2 unidades de fallo en cada 1/α (umbrales de la cuerda sin calcular).
