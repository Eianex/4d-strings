**Qué se ha construido:** la energía de los campos girados del tipo (1/3, 1/3, 1/3) en sus tres copias, con el término de tres campos que la cuerda fija sin libertad: el producto antisimétrico ε. También sus mínimos y las masas de los quarks que salen.
**Qué predicción cambia:** *el término φ³ no da la fase entre materia y antimateria.* El invariante J sale cero, aun poniendo a mano cualquier fase en los Higgs. La idea cae aquí. Queda un efecto propio del 3: de tres parejas de Higgs, el término deja siempre una sin masa a primer orden.
**Qué es nuevo y qué es comprobación:** nuevo aquí, que en nuestro giro a = b = 0 para un solo trío, la prueba de que no elige fase, y una corrección a mis propias reglas (paso 6). Conocido: las fases calculables con Δ(27) y Δ(54) ([1106.5477](https://arxiv.org/abs/1106.5477), leído solo el resumen), lo de Front B-26 (R1462, R1463) y las masas (m, m, 0) de un ε. **Elegido:** el giro y las seis muestras de coeficientes blandos. **Calculado:** todo lo demás.

# build-phase3: ¿elige el orden tres la fase entre materia y antimateria?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17724 y R17760 a R17766, solo propuestas. Un autor, sin lector, nivel árbol, con las reglas de una cuerda con supercompañeras para la energía. Programa: [build_phase3.py](../scripts/build_phase3.py). Salida: [build_phase3.txt](../data/build_phase3.txt). Viene de build-halfcharge (rama `opus-5.5-high/build-nosusytop`, aún sin integrar).

## 1. Una página para el propietario

**Paso 1. La pregunta y la vara.** En los quarks se mide una fase, de 1,1 a 1,2 radianes, que distingue materia y antimateria. Una fase suelta no vale, porque se puede quitar cambiando nombres. Vale un invariante, J, que mide 3 × 10⁻⁵. Éxito: el mínimo de la energía da J distinto de cero sin escoger fases. Fracaso: J = 0.

**Paso 2. Lo que la cuerda permite.** Cada campo girado viene en tres copias, una por punto fijo. Llamo 1, 2 y 3 a las copias en la base natural del giro. Cada copia lleva un momento propio, y los tres momentos forman un triángulo que suma cero:

- 1 + 2 + 3 = 0. **Vale.**
- 1 + 1 + 1 no es cero. **No vale.**
- 1 + 1 + 2 no es cero. **No vale.**

Solo queda el producto de las tres copias distintas, con signo: ε.

**Paso 3. Primera sorpresa.** Yo había propuesto φ³ con un solo trío. *Con un solo trío, ε da cero.* Hacen falta tres tríos distintos, A, B y C, y el término es A · (B × C): el volumen de la caja que forman.

**Paso 4. El mínimo.** La energía solo ve longitudes, ángulos y el volumen. Lo que más baja la energía es que el volumen sea real y positivo. Entonces las tres flechas se pueden escribir con números reales. *No queda fase.* Los tamaños sí pueden salir desiguales. En las seis muestras numéricas la señal es cero.

**Paso 5. Los quarks.** Aunque pusiera fases a mano en los Higgs, a primer orden la matriz de masas es ε por una flecha. Da siempre dos masas iguales y una nula: (m, m, 0). Con esa forma, *J es cero para cualquier flecha*. Doble fracaso: ni fase ni J.

**Paso 6. Una corrección mía.** El programa que uso desde build-nosusytop para las cuerdas sin supercompañeras no miraba las copias. Admitía términos «1 + 1 + 1», que son cero. En D19 sobran 96 de los 314 términos de tres campos girados. El número de (4) que pesan con un escalar no cambia: 14 de 14. Tampoco cambian los medios, 0 de 20. *D17, D18 y las otras no están rehechas.*

**Paso 7. Lo que sí hace el 3.** Con el orden tres hay tres parejas de Higgs, y ε es antisimétrico. Una matriz antisimétrica de tamaño impar tiene siempre un cero. *De tres parejas, dos pesan y una queda ligera,* sea cual sea el vacío. Con dos copias, como en un giro de orden dos, no hay esa obligación. El mismo ε da dos quarks pesados iguales, y la medida pide uno. Por eso no lo presento como éxito.

**Qué decide esto.** La fase no nace en el primer término del orden tres. Si nace en la cuerda, es en términos de más campos, los mismos que dan masa a los quarks ligeros.

## 2. El cálculo

**Los estados** (numérico, orden `right`). El giro (1, 1, 1) ÷ 3, solo a la derecha y en el punto E6, equivale a un desplazamiento que deja SU(3) × SU(3) × SU(3).

- Hay 9 estados de norma 2/3: tres clases de tres copias. Las tres copias de una clase forman el triplete de uno de los SU(3).
- Los únicos tríos de momento total cero son las tres copias distintas de una misma clase.
- A primer orden no hay cambio de cuadro, así que la SU(3) actúa entera. El único invariante de 3 × 3 × 3 es ε. (Simbólico.)
- Cuadra con la izquierda: tres vectores de norma 2 que suman cero tienen producto −1 dos a dos. Eso da un signo menos al cambiarlos de orden, y exige que las copias pongan otro.
- *No hay cociente a/b que ajustar.* En W = a Σφ³ + b φ₁φ₂φ₃ con un solo trío, a = b = 0. Además la carga oculta lo prohíbe por su lado: 3p = 0 no tiene solución.

Diferencia con Front B-26: allí el toro gira a los dos lados, tiene un tamaño libre T y el acoplo (y₀, y₁, y₁). Aquí no hay tamaño libre.

**La energía** (simbólico; muestras en `energy`). Sea G la matriz 3 × 3 de productos entre A, B y C.

  V = Σ |A × B|² + términos D(|A|², |B|², |C|²) + masas − 2 T Re det(A, B, C)

1. T se puede tomar real y positivo cambiando la fase de un campo. Con una sola T no queda fase física en los coeficientes.
2. |A × B|² depende de |G₁₂|. El módulo del volumen cumple |det|² = det G, que contiene 2 Re(G₁₂ G₂₃ G₃₁).
3. Con los módulos fijos, V baja cuando |det| sube, y |det| es máximo cuando G₁₂ G₂₃ G₃₁ es real y positivo.
4. Entonces G es real salvo cambios de fase, y A, B y C se escriben con números reales. Las CP de la cuerda (relations-14, R9763) quedan sin romper.

Las seis muestras: mínimos con las flechas perpendiculares, paralelas o nulas. El invariante Im(G₁₂ G₂₃ G₃₁) es menor que 10⁻¹⁶.

*¿Un tercio de vuelta?* Multiplicar A por w, B por w y C por w no cambia nada. Es una simetría exacta: solo cambia los nombres.

**Los quarks** (simbólico; comprobado en `quarks`). M_u = ε · h y M_d = ε · k. Entonces M_u M_u† = |h|² − (proyector sobre h), y lo mismo para k. El conmutador de dos proyectores de una dimensión tiene rango dos como mucho, su determinante es cero y J = 0. Vale para h y k complejos cualesquiera.

- Con W = ε Hu Hd φ, la pareja ligera de Higgs apunta en la dirección de φ en los dos casos. Luego h y k son paralelos y además no hay mezcla.
- Vale también con varios φ de la misma clase: la suma de matrices antisimétricas es antisimétrica.
- No depende de los tamaños. Por eso no sirve de nada buscar qué los hace desiguales (punto 2 del encargo).

**Control con orden dos y sin giro** (simbólico). Con φ² hay una sola fase por término, y el mínimo la pone real de la misma manera. Tampoco hay J. *En este efecto el 3 no se distingue del 2.* Sí se distinguen en el Higgs ligero: tres es impar y dos no.

**La fuerza fuerte** (argumento físico). Con todo real, las masas no añaden nada a θ a primer orden. No la resuelve: falta el resto de contribuciones.

**La corrección** (numérico, orden `strings`). En las clases 1 y 2 cada campo lleva una sola copia, y la fase de la segunda operación dice cuál.

| Términos t · t · t de D19 | Cuántos |
|---|---|
| clase 0, con ε entre las tres copias | 74 |
| clases 1 y 2, copias distintas | 144 |
| clases 1 y 2, misma copia: *cero* | 96 |

| Parejas de D19 con masa por un escalar | Antes | Con las copias |
|---|---|---|
| (4) de SU(4) | 14 de 14 | 14 de 14 |
| dobletes de media carga, cada lado | 0 de 20 | 0 de 20 |
| (6) | 0 de 4 | 0 de 4 |

- En build-halfcharge escribí que la regla «coincide con el programa anterior». Es cierto, pero *los dos tenían el mismo hueco*. La regla de los planos y la del ángulo son necesarias. Para t · t · t falta una tercera: copias distintas.
- Las cuentas «con un escalar» de la clase t en D16 a D18, N138, N759, N153 y S0, S5, S12 son, por tanto, *cotas superiores*. Las prohibiciones siguen en pie.
- build-17 ya usaba la regla completa para la cuerda con dos copias. Allí 12 de 954 términos valían cero.

## 3. Límites

- Solo el término de tres campos. Con seis, la SU(3) baja a un grupo finito, y ese caso no está mirado.
- El argumento del mínimo usa un solo producto A · (B × C). Si varios productos comparten campos, sus signos pueden pelearse entre sí. No lo he excluido.
- Términos blandos y D: forma general, coeficientes inventados en las seis muestras.
- De las dos referencias abiertas solo he leído los resúmenes. La otra es [1402.0507](https://arxiv.org/abs/1402.0507), sobre qué grupos finitos violan CP por sí mismos.
- La lectura web la hizo un ayudante de lectura de páginas. El cálculo es de un solo autor.

## 4. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17724 | Right-only turn (1,1,1)/3 at the E6 point: the three copies of each class are a triplet of SU(3) and the only first-order coupling of three turned fields is eps_abc; mixed classes and equal copies vanish | symbolic, momenta checked numerically |
| R17760 | For one triplet the cubic term a sum phi^3 + b phi1 phi2 phi3 vanishes identically there: a = b = 0; three different triplets are needed | symbolic |
| R17761 | With W = A.(BxC), D terms and soft terms with one real trilinear, every minimum with a nonzero trilinear can be written with real fields: no CP phase | symbolic, six samples |
| R17762 | Quark masses from eps_abc: (m, m, 0) and J = 0 for any complex Higgs directions | symbolic |
| R17763 | The cubic term of the order-three class does not explain the quark phase: the proposal of build-halfcharge fails at first order | symbolic |
| R17764 | Of three Higgs pairs coupled by eps_abc to any fields of one class exactly one stays massless at first order; an order two has no such rule | symbolic |
| R17765 | Correction: the three-field rule of build_nosusytop ignores the copies; 96 of the 314 t t t mass terms of D19 vanish; the ranks of its (4), (6) and half-charged doublets do not change | numerical |
| R17766 | The one-scalar counts of class t in build-halfcharge for D16-D18, N138, N759, N153, S0, S5, S12 are upper bounds until the copies are counted | numerical |

R17767 a R17769 y R17780 a R17789 quedan libres.

## 5. Siguiente paso exacto

Primero, barato y necesario: *poner la regla de las copias en el programa común y rehacer los rangos de D17 y D18.* Dice si alguna masa ya publicada desaparece.

Después, una pregunta a mano: *¿pueden pelearse los signos de varios productos ε que comparten campos?* Si tres términos no pueden ser positivos a la vez, el mínimo reparte la fase y puede romper CP sin escogerla. Se decide contando signos en un ciclo cerrado de términos, sin buscar vacíos.

**Mapa**

| Idea | Estado |
|---|---|
| φ³ como origen de la fase de los quarks | *cerrada* a primer orden |
| Una pareja de Higgs ligera por cada tres | hecho a primer orden; va unida a dos quarks pesados iguales |
| Fase por términos en pelea o de seis campos | abierta, sin calcular |

**31 de diciembre de 2026, más tarde.** Los dos pasos de la sección 5 están hechos en [build-thirdphase](build-thirdphase.md).
