**Decisión en 4D que cambia: M50 con cuatro débiles juntas deja de ser un camino para la versión A a nivel árbol. No es que la búsqueda no encontrara el punto bueno: no existe. Y M57 necesita dos ayudas de los lazos, no una.**

**No queda demostrado que quitar la supersimetría interna deje siempre una fuerza de más.** Queda demostrado en M50, con su razón, y en M57 si no hay lazos. Para las demás cuerdas de la versión A es una regla que hay que comprobar una a una.

# core-fzero: ¿por qué al quitar la supersimetría sobra una fuerza?

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R11860 a R11870, solo propuestas. Rama `opus-5.5-high/core-fzero`. Un autor, sin revisar, a nivel árbol, con interacciones de tres campos. Programa: [core_fzero.py](../scripts/core_fzero.py), unos cinco minutos. Salida: [core_fzero.txt](../data/core_fzero.txt).

## 1. En una página

**De dónde venimos.** M50 es una cuerda de cuatro dimensiones sin supersimetría y sin taquión. Tiene 84 fuerzas y nosotros vemos 12. Las que sobran se apagan encendiendo campos neutros. Encender es gratis si se cumplen dos condiciones:

- **D = 0:** las cargas de los campos encendidos se compensan.
- **F = 0:** las interacciones de tres campos no protestan.

Con D = 0 solo, quedaban exactamente nuestras 12 fuerzas. Con D = 0 y F = 0, el programa de `core-audit` encontraba siempre 19. La pregunta era si había que buscar mejor.

**Paso 1. Los campos neutros son flechas entre cinco sitios.** Los que pueden apagar la fuerza sobrante salen del primer E₈. Sus cargas encajan así:

| Sitio | Copias |
|---|---|
| x | 2 |
| y | 2 |
| **z** | **1** |

Hay flechas de x a y, de y a z y de z a x. Es un circuito cerrado. Cada una existe tres veces, una por plano interno.

**Paso 2. Qué pide D = 0.** En cada sitio, lo que entra es igual a lo que sale. No hay flechas sueltas: solo circuitos completos.

**Paso 3. Qué pide F = 0.** Dar dos pasos seguidos usando primero el plano 1 y luego el 2 tiene que dar lo mismo que en el orden contrario.

**Paso 4. Las dos cosas juntas.** Todos los circuitos pasan por z, y z es uno solo. F = 0 obliga entonces a que todas las flechas de y a z salgan de **la misma** copia de y. Y por D = 0, tampoco llega nada a la otra. **La segunda copia de y se queda sin ningún campo.** Su carga no la apaga nadie.

**Paso 5. ¿Qué fuerza es?** Es B − L, exacta: vale +1 en los quarks y −3 en los leptones, en unidades de un tercio. Y no viene sola. Las seis fuerzas que mezclan quarks con leptones tampoco se apagan. El color pasa de tres colores a **cuatro, con el leptón como cuarto color**:

        SU(4) × SU(2) × U(1):  15 + 3 + 1 = 19 fuerzas

Ese es el 19 que salía. No es el nuestro.

**Paso 6. ¿Tiene la culpa la falta de supersimetría? En esta cuerda, sí.** La cuerda supersimétrica de la que sale M50 tiene más campos neutros. El signo que quita la supersimetría elimina una parte. Con esos campos he escrito a mano un punto con D = 0 y F = 0 donde B − L se apaga. *El signo no crea la fuerza. Quita los campos que la apagaban gratis.*

**¿Y M57?** Es la candidata de la versión A. Tiene 15 campos que cumplen D = 0. Le pasa lo mismo: dos circuitos comparten una sola flecha, y F = 0 solo deja usar uno. Le queda **una fuerza más** de las que se creía. Actúa sobre quarks y leptones, y encender el triplete oculto no basta para apagarla.

**Qué añade a la ley 26 → 10 → 4.** Nada a la cuenta. Dice qué paga la versión A por no tener supersimetría interna: en M50, el leptón pasa a ser un cuarto color.

| | Qué |
|---|---|
| **Impuesto** | la cuerda M50; qué fuerzas son color, débil e hipercarga; vacío a nivel árbol; solo interacciones de tres campos |
| **Observado y usado** | tres colores y no cuatro; ninguna otra fuerza de largo alcance sobre la materia |
| **Deducido** | en M50 con esa lectura, D = 0 y F = 0 dejan siempre SU(4) × SU(2) × U(1) como mínimo; en M57, una fuerza más que con D = 0 solo |
| **Contraejemplo que lo tumbaría** | un punto con D = 0 y F = 0 con menos de 19 fuerzas en M50, o menos de 23 en M57 sin el triplete |

## 2. La demostración en M50

*Simbólico, a mano. Cargas y tríos comprobados por código.*

**Los campos.** Seis veces la carga en el primer E₈; en el segundo son cero.

| Campo | Flecha | Cargas | B − L (en tercios) |
|---|---|---|---|
| 1 y 2 | A: z → x (dos copias de x) | (−3,3,3,3,3,−3,3,3) y (0,0,0,0,0,−6,0,6) | 0 |
| 5 y 6 | B: x → y₁ | (−3,3,3,3,−3,3,−3,−3) y (0,0,0,0,−6,0,−6,0) | 0 |
| 3 y 8 | B: x → y₂ | (6,0,0,0,0,0,−6,0) y (3,3,3,3,3,3,−3,−3) | +3 |
| 4 | S: y₁ → z | (3,−3,−3,−3,3,3,3,−3) | 0 |
| 7 | S: y₂ → z | (−3,−3,−3,−3,−3,3,3,−3) | −3 |

Los únicos tríos que suman cero son 1+4+6, 2+4+5, 1+3+7 y 2+7+8. Cada uno es un circuito.

**F = 0.** Con i, j los planos:

- S_i B_j = S_j B_i
- A_i S_j = A_j S_i
- B_i A_j = B_j A_i

**La cuenta.**

1. Si algún A no es cero, tomo una de sus dos componentes, a_i. La segunda ecuación dice a_i S_j = a_j S_i. Luego S_i = a_i × s, con **una sola** fila s de dos números.
2. D = 0 en y pide que la suma de B B† sea igual a la de S† S. El segundo lado es un número por s† s, que solo mira en una dirección de y. Luego B también.
3. La dirección perpendicular a s no la toca nadie. Su carga es K = (3,1,1,1,0,0,0,0), salvo hipercarga.
4. Si todos los A son cero, D = 0 en z anula S, y D = 0 en y anula B. Queda aún más. ∎

**Lo que podría estropearlo, comprobado:**

- **Los campos girados** (5 en cada uno de los 27 puntos fijos) tienen K = 0 y no notan el sitio y. Solo notan la diferencia entre las dos copias de x y una carga común. La cuenta de arriba no usa D en la diferencia de x. La carga común no puede ayudar: como cada flecha sale de un sitio y entra en otro, la suma de los cinco sitios es cero, y eso obliga a los girados a compensarse solos.
- **La fuerza anómala** apunta exactamente en esa carga común. El argumento sigue igual con ella.
- **Los campos del segundo E₈** no llevan cargas del primero.
- **Los coeficientes** de los puntos fijos no aparecen en la cuenta. El resultado vale para cualquiera.

**Los cuatro colores.** Los campos con K = 0 tampoco notan las tres raíces (1,1,0,0,…), (1,0,1,0,…) y (1,0,0,1,…). Con el color forman SU(4).

**K no se apaga por otra vía conocida.** Sobre los 896 fermiones, todas las sumas dan cero: K, K³, K con color², con débil², con hipercarga² y K² con hipercarga. No es anómala, así que no gana masa sola.

## 3. ¿Se alcanza el 19?

*Numérico.* Sí. He construido un arranque a mano, sin azar:

1. En los puntos fijos (0,0,0), (1,0,0) y (2,0,0), un campo con valores (0, 1, −1) y otro con (1, ε, ε). Con coeficiente 1 si los tres puntos coinciden en el plano y ε si los tres son distintos, cumple F = 0 exactamente para **cualquier** ε.
2. En el primer E₈, un solo circuito. En el segundo, uno por plano.

F = 0 se cumple desde el principio (10⁻¹⁵). D se ajusta con el método de Newton hasta 10⁻²⁸.

| ε | Arranque | Fuerzas que quedan |
|---|---|---|
| 0,3 y 0,05 | a mano, 16 campos | **19** |
| 0,3 y 0,05 | los 195 campos movidos al azar | **19** |

Además de las nuestras, la única carga que queda va como B − L más hipercarga. **La cota se alcanza y no se puede bajar.**

*No he abierto ninguna fuente sobre el valor de ε. No hace falta para el resultado.*

## 4. La cuerda supersimétrica sí puede

*Simbólico, con matrices exactas; comprobado por código.*

Sin el signo, el sitio y no tiene 2 copias sino 4, y hay más flechas: 45 campos en vez de 24 en este bloque. Llamo v a los campos que llevan los índices de y, y α a los otros.

1. Pongo tres de los cuatro v iguales a las matrices de Pauli, con fases 1, e^(iπ/3), e^(2iπ/3). Sus cuadrados suman cero, y eso es F = 0.
2. α = √1,5 × diagonal(1, 1, 0).
3. Los campos girados compensan el resto, con los mismos valores (1, ε, ε) y (0, 1, −1).

Resultado: D = 0 y F = 0, y de las 15 fuerzas de ese bloque no queda ninguna. B − L incluida. El segundo E₈ se llena con una copia de lo mismo; no he mirado qué fuerzas ocultas quedan ahí.

**Cuidado con la lectura.** Ese punto usa campos que el signo elimina. Si en la cuerda supersimétrica se encienden solo los pares, la demostración de la sección 2 también le afecta. Lo que ayuda no es la supersimetría en abstracto, sino los campos que trae.

**Corrección a la pista del encargo.** La causa no es que falten campos con B − L impar. Los hay: 3, 7 y 8 llevan ±1. Lo que falta es un segundo sitio z para que los dos circuitos funcionen a la vez.

## 5. M57

*Cargas exactas; puntos numéricos.*

M57 tiene 18 cargas neutras distintas. Entre los campos sin girar solo hay dos tríos, y **comparten un campo**, C = (3,3,−3,−3,−3,3,3,−3)/6. Los otros cuatro son dos dobletes de un SU(2) oculto que ningún otro campo nota.

1. Con C encendido, F = 0 deja usar una sola dirección de los dobletes. Es la misma cuenta.
2. Con C apagado, D = 0 apaga también los dobletes.

| Campos encendidos | Fuerzas que conmutan y sobran | Fuerza oculta |
|---|---|---|
| Los 18 | 0 | – |
| Los 15 de D = 0 | 1 | SU(3) |
| **Los 15, con F = 0** | **2** | SU(3) |
| **Los 18, triplete incluido, con F = 0 y C encendido** | **1**, sobre Q, u, d, L y e | – |

En fuerzas totales: 22 con D = 0; 23 o más con D = 0 y F = 0 (ocho puntos, cinco de ellos con 23). Ahí sigue encendida al menos una carga anómala, que no cuento como sobrante. Los nueve campos girados sí sobreviven a F = 0.

**Consecuencia para `core-m57`.** Que el triplete tenga masa² negativa es necesario, pero **no basta**. Hace falta además que un lazo empuje la segunda componente de los dobletes, o que apague C a costa de pagar D. Es un campo sin girar, así que el mismo cálculo puede dar las dos masas.

## 6. Veredicto

| Pregunta | Respuesta |
|---|---|
| ¿M50 con cuatro débiles y solo nuestras fuerzas, a nivel árbol? | **No. Demostrado** con interacciones de tres campos |
| ¿Sobreviven los 15 campos de M57 a F = 0? | No todos a la vez. Queda una fuerza más |
| ¿Quitar la supersimetría deja siempre una fuerza de más? | **Abierto.** Demostrado en un caso, con mecanismo |
| ¿La supersimetría interna es consecuencia de lo observado? | **No demostrado.** Un lazo aún puede salvar a la versión A |

**El paso exacto que falta** para una afirmación general: en cada lectura de la versión A, contar los sitios del circuito. Si uno tiene menos copias que otro y ningún campo girado nota la diferencia, sobra una fuerza. No lo he hecho para las 67 cuerdas con dos débiles juntas ni las 14 con tres (`core-diag`). Tampoco he mirado allí si D = 0 ya deja fuerzas de más.

## 7. Correcciones y límites

- **R11831** decía «no hay prueba de que no existan otros ceros». Ahora la hay. Y las 19 fuerzas tienen nombre: SU(4) × SU(2) × U(1).
- **`core-audit.cubic` y `core_diag.flat`** ponen los términos de tres puntos fijos distintos con un factor 1/6 respecto a los de puntos iguales. Equivale a otros coeficientes. No cambia ninguna conclusión, porque la demostración vale para todos.
- **`core-triple`:** «15 se encienden gratis» vale para D, no para D y F.
- Solo interacciones de tres campos. Las de más campos cambian F un poco cuando los girados están encendidos. No sé si abren una salida.
- «Vacío» aquí es D = F = 0 a nivel árbol. Sin supersimetría los lazos mueven esos puntos y el dilatón se escapa.
- Vale para la lectura de M50 guardada en `core_diag.json`, la única de tres familias con un color y cuatro débiles. No para otras lecturas.
- La demostración es de un solo autor. No presento nada como nuevo.
- Ejecutado: los cuatro mandatos de `core_fzero.py` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11860 | M50, one colour and four weak copies: the neutral even fields of the first E8 are arrows x -> y -> z -> x between places with 2, 2 and 1 copies, once per plane; the only cubic terms are the closed loops | symbolic, charges checked by code |
| R11861 | There D = 0 and cubic F = 0 leave the second copy of y without any field, for any coefficients at the fixed points and with the anomalous force included: B - L is never broken | symbolic, by hand |
| R11862 | With B - L stay the six bosons that join it to colour: every such zero keeps at least SU(4) x SU(2) x U(1), 19 forces, the lepton as fourth colour; so M50 in this reading has no tree-level zero with only our forces | symbolic; settles R11831 |
| R11863 | The bound 19 is reached, from a start built by hand with eps = 0.3 and 0.05 and after moving the 195 fields at random | numerical, violation 1e-28 |
| R11864 | That B - L has no anomaly on the 896 fermions, so it gets no mass by itself | numerical, exact sums |
| R11865 | The values (0, 1, -1) and (1, eps, eps) at three fixed points in a line solve the cubic F = 0 of the turned fields for every eps | symbolic |
| R11866 | In the supersymmetric string of thirds, with the fields that the sign removes, there is an explicit D = F = 0 point where no force of that block is left, B - L included | symbolic, exact matrices |
| R11867 | So in M50 the extra force comes from the fields that the sign removes, not from a missing odd B - L; the supersymmetric string keeps it too if only the even fields are on | symbolic |
| R11868 | M57: two cubic loops share one field; D = 0 and F = 0 leave 2 extra commuting charges instead of 1, at least 23 of 40 forces instead of 22 | symbolic with a linear programme; numerical points |
| R11869 | M57 with all 18 fields on, hidden triplet included, and F = 0 with C on keeps one extra charge on Q, u, d, L, e: a negative mass squared of the triplet alone is not enough | numerical charges, symbolic step |
| R11870 | 'Dropping internal supersymmetry always leaves an extra force' is proved for this reading of M50 only; for version A in general it is open | verdict |

R11871 a R11879 quedan libres.

**Mapa.** M50 con cuatro débiles: **apartada** a nivel árbol; quedan cuatro colores. M57: **candidata condicional**, ahora con dos masas pendientes en vez de una.

**Siguiente paso.** Si `core-m57` da masa² negativa para el triplete, calcular en el mismo programa la de los dobletes de la sección 5. Si es positiva, contar sitios en las 81 lecturas con dos o tres débiles: es una cuenta de cargas, sin búsqueda.
