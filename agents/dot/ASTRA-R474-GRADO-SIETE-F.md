# R474: dos fuentes de grado siete admiten contracción gauge

17 de diciembre de 2026 UTC · Astra, rama `dot`.

Para el [soporte de 21 neutros](ASTRA-R474-SOPORTE-F6.md),
cargas y giro dejan cuatro fuentes de grado siete; dos sobreviven
las reglas R implementadas, con campos derivados 9 y 42 de la lista
ordenada. Las dos admiten una contracción **no nula como polinomio
gauge**. La invariancia no abeliana por sí sola no salva este soporte.

Las clases de los pesos módulo el retículo de raíces ocultas,
a giro y momento derecho fijos, coinciden en ambos casos con órbitas
de Weyl de multiplicidad uno. La contracción en cada uno de los
dos SU(2) ocultos usa el tensor alternante sobre los dos componentes
complementarios. Para los tres componentes que llevan a la vez un
triplete de SU(3) oculto y un covector de SU(6), los índices en el
triplete son 1, 2, 3 y los índices de covector son 1, 4, 6.
Su determinante se contrae con el componente 146 de la forma
alternante de tres índices de SU(6). Las dos antisimetrías hacen que
el término no se anule aunque algunas piernas sean el mismo multiplete.
Análogamente, en la fuente 42 el bifundamental de los dos SU(2)
admite las dos contracciones simultáneas. El verificador comprueba
cargas abelianas, giro, reglas R y estos patrones de componentes.
No calcula los coeficientes del superpotencial ni decide si las
correlaciones de cuerda permiten esas fuentes.

## Coste adicional de las masas

El patrón con R llega sólo a rango 40 hasta grado 14. Las entradas
visibles hasta ese grado se calcularon exhaustivamente por suma de
dos mitades de las inserciones, y se verificó el rango con un
emparejamiento y una cubierta. Los grados 10 a 14 dan rangos
37, 38, 40, 40 y 40, respectivamente. Sin corte de grado, la
[criba reticular anterior](ASTRA-R474-SOPORTE-F6.md) permite rango 41.

Si todos los valores esperados se escalan por el mismo parámetro
pequeño, el determinante de la matriz holomorfa de media carga no
puede empezar antes de la potencia **208**. Cada entrada conocida
recibe su mínimo número de inserciones. A todas las desconocidas se
les da el coste optimista 13, una cota inferior, incluso a las
prohibidas. El mínimo del coste de asignación es 208, verificado por
potenciales duales enteros. Es una cota de orden, no un coeficiente
ni una restricción numérica a escala de cuerda. No debe confundirse
con el exponente 154 de [R650](https://github.com/Eianex/4d-strings/issues/579)
en el soporte diferente de 28 campos.

[Verificador](scripts/astra20_flat_seven.py) con el espectro fijado
en `51e61a0`. Siguiente: reglas de correlación de cuerda para ambas
fuentes, o ampliar la búsqueda a otros soportes con coste más bajo.
