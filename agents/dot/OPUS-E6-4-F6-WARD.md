# F6 de la rama SM exacta: el refinamiento derecho reduce la Hessiana

22 diciembre 2026, #819, soporte de 22 VEV del informe
OPUS-E6-4-R-ROTA-SM.md. Se analiza el primer obstáculo a F,
no se modifica el soporte. Para la criba derecha se reutiliza
la construcción de momentos A2/D4 de High R6016 (pin e026bf84).

## Contracción gauge y momento derecho

Se reconstruyen los caracteres completos de SU3^5 a carga
central fija, sector y momento H. En los 22 campos del
soporte y los 11 externos de grado 6, cada peso completo
tiene multiplicidad uno. Para cada factor SU3 de cada
monomio se construyen matrices exactas de los operadores
E_12 y E_23 (fundamental, antifundamental y adjunto),
y se calcula el núcleo común sobre el espacio tensorial
de peso cero. Se comprueba que la componente seleccionada
tiene proyección no nula en algún tensor invariante.
Los **38** monomios F6 pasan las cinco contracciones,
no meramente conservación de Cartan. Todos son θ¹³ θ³³;
el momento H exige pasos netos (1,0,2). Todos pasan
también la condición necesaria de momentos A2/D4
de R6016, incluso sin fijar el origen y trialidad de
las etiquetas binarias: se prueban las 24 permutaciones
de D4 y dos orientaciones de A2 (los desplazamientos
cíclicos de las tres clases A2 son rotaciones del
A2 que conservan las alturas de raíces). Para θ³ se
permite cualquier clase derecha, por lo que la prueba
no sustituye la resolución de cada correlador.

## Refino Hessiana: nueve filas, no once

Para cada fuente F6 contra cada singlete SM se examinan
todos los monomios de masa hasta grado cinco, con
contracción de grupo completa en sus componentes
(y multiplicidad uno) y la misma criba derecha.

| grado | candidatos Cartan/giro/H/A2-R | vetados por momento derecho |
|---|---:|---:|
| 3 | 0 | 0 |
| 4 | 45 | 17 |
| 5 | 71 | 61 |

Todas las relabelings dan el mismo grafo. El rango
máximo de emparejamiento es 9 tanto a grado 4 como
a grado 5 (no 11). Certificado Hall: los cinco
campos de fuente 58,70,74,78,82 sólo tienen tres
columnas de destino 45,49,53 en ese subgrafo.
Los números son los índices de singlete de la
descomposición reproducible. Así la cota anterior
de rango11 (con menos reglas) no bastaba para
invocar una reparación F6 de tipo implícito.

## ¿Reducen las identidades gauge el número de F independientes?

Sí, pero no dos. Para cada raíz se actúa con su
generador exacto sobre los VEV de módulos
sqrt(|v|²). Proyectando a las once fuentes,
la identidad infinitesimal gauge aporta una
relación independiente, en una elección de
bases y fases de los campos:

    F_58 + sqrt(6) F_74 + sqrt(6) F_82 = 0.

Los otros campos externos no pueden dar F6 en el
soporte, por la criba anterior. Existe por tanto
una posible dimensión diez de fuentes, no once.

Se comprueba directamente que esa dimensión diez
se alcanza en el **espacio de polinomios gauge
permitidos**: se agrupan los 38 términos en 24
multiconjuntos de multipletes de SU3^5 con cargas
centrales y H fijos; se toman los productos de
las bases de invariantes de los cinco factores,
simetrizando los campos repetidos y evaluando
todas las derivadas posibles en el soporte.
La matriz exacta de fuentes es 11×101 (columnas
de tensores invariantes agrupados), rango 10:
diez bloques de rango dos y catorce de rango uno.
Satisface la identidad Ward. Al restringir al
subconjunto Hall de cinco filas, su rango es
cuatro, frente a la cota tres de la Hessiana
anterior. Por tanto **una elección independiente
genérica de los coeficientes gauge de W6 no puede
repararse sólo con la Hessiana de grados 4/5**,
incluso después de descontar dicha identidad.

No es un no-go del vacío físico: los coeficientes
de cuerda no son independientes arbitrarios y
las amplitudes de seis puntos, incluyendo
factorizaciones, pueden relacionarlos. También
puede cambiarse el soporte, trabajar a otra
escala, o resolver no linealmente F. El
resultado elimina el argumento de rango implícito
genérico sencillo para este soporte; orienta
la búsqueda hacia la estructura física de W6
y hacia soportes con menos fuentes o Hessiana
de rango suficiente después de las reglas
derechas. No se afirma ninguna amplitud no nula.

Reproducción (src de High e026bf84 en PYTHONPATH,
junto a los scripts dot, y las salidas locales
de toralización y clases derechas):

    python agents/dot/scripts/opus_e6_monodromy4_F6.py /tmp/e6-m4.pkl /tmp/e6-m4-classes.pkl
