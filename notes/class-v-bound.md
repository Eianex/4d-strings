# Dos límites del vacío de siete campos de clase V

## Qué se gana al retirar los bilineales

**R028, comprobado por código.** En el espacio de cargas de [R027](astra-class-v.md)
hay 36 de las 420 componentes. Ocho tienen una opuesta. Activar una de esas
ocho permite por cargas una fuente bilineal. Buscamos siete pesos independientes
del mismo espacio que compensen el término de Fayet–Iliopoulos (FI) con
módulos cuadrados estrictamente positivos.

Si como máximo uno de los siete tiene opuesto, siempre hay una fuente
permitida por cargas de grado tres, cuatro o cinco. R027 ya exhibe una base
con dos bilineales y sin candidatos de grado superior. Por tanto dos es el
mínimo de bilineales para excluir **por cargas** todos los grados superiores
en esta clase de bases.

### Certificado de la búsqueda

Tomamos como referencia la primera base de R027 y multiplicamos todas las
coordenadas por cuatro para trabajar con enteros. La dirección FI en esa
base es proporcional a (42,42,6,6,6,12,30). Hay 8 347 680 conjuntos de
siete pesos entre 36 antes de aplicar las condiciones.

- Descartamos los conjuntos con dos o más pesos que tienen opuesto.
- Para cada suma de dos, tres o cuatro factores con repetición, buscamos una
  carga externa opuesta. Esa carga tiene que estar en el mismo espacio.
  Si existe, el conjunto que contiene los factores ya permite una fuente
  de grado tres, cuatro o cinco, contando la pata externa.
- Para cada vector no nulo de siete entradas iguales a −1, 0 o 1 cuya
  evaluación sobre la dirección FI sea no negativa, exigimos algún peso
  activo con evaluación positiva. Si todos dieran valores no positivos,
  su suma con coeficientes positivos solo podría ser no negativa si todos
  fueran cero. Eso impediría que los siete pesos generasen el espacio.

La enumeración recorre los índices en orden creciente y deja de extender
una selección al incumplir una condición irreversible. Solo quedan ocho
conjuntos. Los ocho tienen rango seis. Estos filtros son condiciones
necesarias y bastan para la exclusión incluso sin imponer las restricciones
de las raíces fuera de la diagonal.

### Ejemplo sin bilineales

En el orden de R027, los índices (50,76,83,202,215,305,368) con módulos
cuadrados relativos (168,72,168,72,120,192,168) cumplen el balance y ninguna
diferencia es una raíz. El índice quiral se conserva. El único candidato
hasta grado cinco tiene pata externa 251 e inserciones 50, 76, 305 y 368.
La suma de cargas internas H es (2,2,1). Falta calcular la amplitud.

## Una obstrucción al romper SU(5)

**R031, prueba exacta de pesos.** Mantenemos activos los siete campos.
Usamos el bloque de SU(5) en las posiciones cartesianas (9,13,14,15,16),
desde cero. Las tres primeras corresponden a color y las dos últimas a la
simetría débil. Las diferencias entre posiciones consecutivas son las
cuatro raíces simples. Las raíces primera, segunda y cuarta generan las
direcciones de Cartan de color y de la simetría débil.

Añadir esas tres raíces a los siete campos da rango diez. Añadir también
la raíz que conecta ambos bloques da rango once. Entre las 420 componentes
solo seis tienen etiquetas nulas para las tres primeras direcciones exigidas
y etiqueta no nula para la conexión. Cada una eleva por sí sola el rango
diez a once y pertenece al mismo espacio de rango once. Las de etiqueta
totalmente nula tampoco pueden romper SU(5) en el espectro estudiado.
Ningún peso tiene las etiquetas de una raíz de SU(5), así que los operadores
de subida y bajada no tienen adónde llevar un peso de etiqueta cero.

**Consecuencia algebraica.** Una hipercarga que preserve los siete campos,
el color y la simetría débil se anula en el espacio de rango diez. Si se
anulara sobre una de las seis candidatas, se anularía en todo el espacio
de rango once, incluido SU(5). El argumento permite añadir cualquier
dirección de Cartan oculta compatible con las simetrías conservadas.

Los veinte pesos netos de las dos representaciones de dimensión diez
están íntegramente en el espacio de SU(5) tras la proyección. Para dar
hipercarga no nula a sus dobletes de quarks se necesita una componente
de SU(5). Las dos representaciones de dimensión cinco sí tienen carga
adicional. La conclusión solo restringe la ruptura adicional por estos
campos, conservando el espacio original y la identificación indicada.
El vacío de cuatro campos de Opus en [#113](https://github.com/Eianex/4d-strings/issues/113)
requiere su propio análisis.

**Reproducción.** La prueba [de clase V](../tests/test_astra_class_v.py)
reconstruye el espectro y utiliza [la enumeración](../src/strings4d/class_v_sources.py).
Se comprueban condiciones de carga y rango. Quedan fuera los coeficientes
del superpotencial, otros sectores y los cambios de vacío que reduzcan o
sustituyan el espacio de los siete campos.
