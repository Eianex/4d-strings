# Cuándo el momento interno retrasa una fuente de clase V

**R032, comprobado por código con aritmética exacta.** En el espacio de
[R027](astra-class-v.md) distinguimos una interacción compatible con las
cargas de una que también conserva el momento derecho en la esfera.
El grado cuenta todos los campos del término, incluido aquel respecto al que
se deriva el superpotencial. Los bilineales se cuentan solo por cargas.

## El candidato de grado cinco

Reconstruimos los vértices en el marco de fases para los giros del uno al
cinco. La terna formada por carga izquierda, giro y carga interna escalar
identifica sin ambigüedad cada una de las 420 componentes de R027.
Para cada término de grado al menos tres, sumamos sus cargas internas
escalares y llamamos H al resultado. Con dos fermiones en la esfera se
requieren H menos (1,1,1) cambios de imagen, componente a componente.
Exigimos enteros no negativos y comprobamos si las raíces disponibles
pueden compensar la suma de momentos derechos. Admitimos todas las raíces
de la fase adecuada en cada cambio, una sobreestimación deliberada.

Para la componente 251 con inserciones 50, 76, 305 y 368 de
[R028](class-v-bound.md), H vale (2,2,1). Hace falta una raíz en cada
uno de los dos primeros planos. En unidades de un sexto, la única pareja
ordenada es (0,0,0,−6,0,0,6) y (6,0,−6,0,0,0,0). Su suma cancela
el momento. Quedan por determinar los coeficientes de la supercorriente
y las posibles cancelaciones de la amplitud.

## Búsqueda en las 36 cargas del mismo espacio

Repetimos los cortes de positividad de R028 y admitimos como máximo un
bilineal. Ahora una fuente de grado tres a cinco solo elimina una selección
si también pasa los dos filtros internos. Quedan 34 conjuntos. Dieciséis
tienen rango siete y balance de Fayet–Iliopoulos estrictamente positivo.
Ocho cumplen además la condición suficiente de que ninguna diferencia
entre pesos activos sea una raíz gauge. No descartamos físicamente los
otros ocho, que requerirían examinar los términos fuera de la diagonal.

Para cada una de las ocho bases resolvemos exactamente qué multiplicidades
de los siete campos compensan cada una de las 420 cargas externas.
La independencia garantiza unicidad. Solo conservamos soluciones enteras
no negativas. Cada base tiene un bilineal por cargas y dos candidatas de
grado nueve tras el filtro interno, ninguna de grado tres a ocho.
La componente 255 aparece en las ocho. Por tanto, si exigimos cero
bilineales bajo estas mismas condiciones, siempre queda ya una candidata
de grado tres a cinco.

Por ejemplo, los índices (48,86,99,215,221,306,334) tienen módulos cuadrados
relativos (60,72,48,72,48,108,72). La componente 371 se empareja con 48.
La componente 241 admite por cargas los campos 86, 99, 221 y 306,
pero falla el momento derecho. Las componentes 255 y 369 usan los siete
campos una vez y repiten respectivamente 306 y 86. En ambos casos H vale
(2,3,4), de modo que hacen falta uno, dos y tres cambios de imagen.

[Prueba reproducible](../tests/test_astra_class_v.py) y
[enumeración](../src/strings4d/class_v_sources.py). El alcance se limita
a fuentes elementales entre las componentes torcidas indicadas. El cálculo
no determina masas, amplitudes ni la anulación de las derivadas del
superpotencial. Se mantiene la restricción de hipercarga de R031.
