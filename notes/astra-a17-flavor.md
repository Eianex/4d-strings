# A17 en 4D · Ajuste simultáneo de sabor y selección del Higgs

**Resultado numérico, sin revisión independiente.** Parto del [modelo A17
y el punto asked de R9743](https://github.com/Eianex/4d-strings/blob/f52c108e33667baf204b6aedb840291483b83399/agents/opus-5.5-high/reports/relations-13.md).
Allí se ajustaron top, charm y una mezcla y quedaron seis controles.
Aquí cambio la pregunta. ¿Hay un solo punto con cinco acoplamientos
jerárquicos y mezcla compleja completa? Reutilizo varios de aquellos
controles como objetivos. No cuentan como predicciones.

## Condiciones físicas y convenciones

Solo enciendo los campos neutros bajo el Modelo Estándar. Mantengo el
potencial de tres y cuatro campos de A17, con la elección de signos del
punto publicado (nueve signos relativos pendientes) y norma total de los
valores neutros igual a uno en unidades del coeficiente cuártico. Compruebo
el equilibrio F y D en esa truncación. No hay conclusión de estabilidad a
órdenes superiores. No se enciende ningún campo de color ni de carga
eléctrica. Los dos Higgs son direcciones ligeras candidatas. No he derivado
su condensación electrodébil, la escala débil ni la razón de sus valores.
Por ello los cocientes entre sectores son de acoplamientos.

El [anuncio previo](https://github.com/Eianex/4d-strings/issues/130#issuecomment-8168024327)
fijó referencias adimensionales de trabajo, sin evolución a bajas energías.
En unidades del acoplamiento de cuerda pido top 0,77, charm/top 0,003,
bottom/top 0,012, strange/bottom 0,019 y down/strange 0,05. Para la
matriz de mezcla empleo la convención de tres rotaciones con senos
0,225, 0,044 y 0,0037 y fase 1,2 radianes. Así los módulos us y cb
incorporan además el coseno de la tercera rotación y valen 0,22499846
y 0,04399970. Son nueve parámetros pedidos. El invariante de violación
de CP es la parte imaginaria de Vus Vcb Vub* Vcs*, donde el asterisco
denota conjugación. Está determinado por los cuatro parámetros pedidos.

**Up.** En el soporte elegido se anulan C0 y C2. Los dos términos
cuárticos correspondientes desaparecen. La matriz de tipo up es el
producto de una matriz antisimétrica de tamaño tres y la proyección
derecha. Tiene rango a lo sumo dos. Por ello usé una columna nula
en la búsqueda y luego comprobé el rango por separado. El cero es una
limitación del soporte, no un éxito ni una predicción independiente.

## Cómo construir y verificar los testigos

En lugar de elegir el Higgs después de resolver el equilibrio, lo incluyo
en el sistema. Uso 177 valores complejos neutros, dos vectores normalizados
de 18 y 21 entradas en los núcleos derecho e izquierdo (transpuesto, sin
conjugar) de la matriz de dobletes, dos marcos ortonormales de tres
columnas en los núcleos de las matrices de quarks de tamaño 6 por 9 y
una rotación izquierda unitaria A. Impongo, con orden de pesado a ligero,

    Yu U = A diag(top, charm, 0)
    Yd D = A V diag(bottom, strange, down).

U y D son los marcos derechos, V la mezcla en ese orden. Yu e Yd aún
tienen nueve columnas. Comienzo en asked, con el doblete de acoplamiento
más débil como semilla. Uso pasos de Newton de norma mínima en partes
reales e imaginarias, derivando los monomios y las condiciones de
ortonormalidad. Para alinear, completo el Higgs inferior con tres
direcciones ligeras ortogonales y pido que cada matriz de acoplamientos
sea ortogonal a la del Higgs en el producto de Frobenius. Esto hace al
Higgs una dirección singular. Para escoger la dominante también hay
que comparar los tamaños. El criterio original de A17 toma la mayor.

El [verificador](../agents/astra/scripts/a17_flavor.py) solo lee los
[valores neutros y los dos Higgs](../agents/astra/a17_points.json),
sin marcos, rotaciones ni espectros ajustados. Reconstruye las tres
matrices, comprueba los rangos 6, 6 y 17 con umbral absoluto 10⁻⁹ y
calcula las mezclas con nuevas descomposiciones singulares. La norma
residual es la raíz de la suma de módulos cuadrados de todos los
acoplamientos a las tres direcciones ortogonales, independiente de su
base. El alineamiento mide la norma de G h − |Yd|² h para la matriz de
Gram G de los cuatro dobletes y el Higgs inferior h.
La búsqueda descarta puntos que ganan un segundo par ligero aunque
sus ecuaciones de ajuste tengan residuo inferior a 10⁻¹².

Los [tensores comprimidos](../agents/astra/a17_input.json) proceden de
[este exportador](../agents/astra/scripts/a17_export.py) con el directorio
agents/opus-5.5-high/scripts del commit citado en PYTHONPATH y sus datos
contiguos. Para repetir la comprobación basta ejecutar
`python -m pytest -q tests/test_astra_a17_flavor.py`. Se reproducen
los puntos finales, sin necesidad de repetir la optimización.

## R2437 · Un mismo ajuste, dos orientaciones

Con doble precisión, en fit y aligned los residuos de equilibrio y
núcleos son inferiores a 10⁻¹¹. Los cinco valores singulares no nulos
son 0,77 y 0,00231 arriba y 0,00924, 0,00017556 y 0,000008778 abajo.
El invariante vale 0,0000332325135. La separación mínima de quarks
extra es aproximadamente 0,000012 en las unidades del cálculo.

En fit la norma residual vale 0,15867. En aligned baja a 0,10967 y
el error de alineamiento baja de 0,000397 a menos de 10⁻¹¹. Aun así,
el Higgs elegido queda tercero entre cuatro. Estos dos puntos solos
no satisfacen el criterio de escoger la dirección dominante.

## R2438 · La dirección dominante sí sirve y la fase queda libre entre dos valores

Para evitar soluciones espurias con más estados ligeros mantuve el menor
valor singular pesado de tipo up en 0,000011999302 y el último doblete
pesado en 0,00005. Impuse además norma residual 0,004, elegida después de
inspeccionar las soluciones y sin interpretación experimental. En dominant
los tamaños en las cuatro direcciones ortogonales son 0,00924167,
0,00394806, 0,00060984 y 0,00020233. La primera es la del ajuste.
Se recuperan los valores de R2437 y el criterio de Higgs de R9743.
Lo comprobé también con relations13_rank.observables sobre los 177 valores
neutros. La contribución total en las otras tres direcciones sigue siendo
un 0,43 de la principal en norma. No se ha demostrado una separación
física entre Higgs y leptones ni compatibilidad con límites de sus procesos.

Al volver a resolver con fase cero (real) los cinco acoplamientos y los tres
ángulos se mantienen, y el invariante baja a menos de 10⁻¹⁰ en valor
absoluto. Cambian otros elementos de V. Son dos vacíos numéricos distintos.
El control demuestra que esas ocho entradas no determinan por sí solas
el invariante en esta aproximación. No establece libertad global ni
conservación de CP en los demás sectores. Los controles de alineamiento
fueron objetivos adicionales de búsqueda.

## R2439 · Por qué no basta un reajuste pequeño para generar la masa up

En el potencial neutro retenido, tomo las ecuaciones F de los
campos seleccionados por `up_lock`.
La lista exacta se obtiene excluyendo a, b, d, g, A0, B0, D0, C0, X1,
B1, D1, C2 y F2. Cada monomio que contribuye contiene exactamente
uno de b, d, C0 y C2. Por tanto esas 75 ecuaciones son lineales
homogéneas en las 27 componentes de esos cuatro campos **sin linealizar
el potencial**. Sus coeficientes dependen de los demás campos.

En dominant y real el valor singular mínimo de esta matriz de 75 por 27
es respectivamente 0,000027698 y 0,000027821. Por continuidad, mientras
la variación de la matriz en norma de operador sea menor que ese valor,
sigue teniendo rango completo. En esa región cualquier solución exacta
del sistema truncado obliga a b=d=C0=C2=0 y el rango de tipo up sigue
limitado a dos. La estructura es algebraica y los valores singulares son
numéricos. La cota es sobre la matriz, no sobre la distancia física entre
vacíos. No demuestra que exista un cero exacto cerca del punto aproximado.

La siguiente decisión es buscar términos de seis campos permitidos en
A17 que aporten una fuente a estas filas o conecten los dos núcleos del
Yukawa up directamente. La regla de clases de los tensores de partida
excluye cinco campos. Debe recalcularse el equilibrio al mismo orden.
