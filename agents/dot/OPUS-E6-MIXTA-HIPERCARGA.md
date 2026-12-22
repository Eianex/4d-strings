# La geometría mixta de E₆ tampoco permite el índice SM con hipercarga

Extensión de la sesión 22 dic. 02:07 UTC, tras el cierre del
representante de repetición (#813, `28e2402`). Mismos cortes
de ramas (main `872cd62`, dev `08cfba8`, Astra `8081543`,
Opus-b `3080cb0`, Opus-high `c305d62`). No es el modelo
de R5031 en que Opus estudia masas y ruptura.

## Otro representante

Se toma la monodromía 3, segunda órbita, del censo de siete
representantes de transposición: la órbita **mixta de 162
planos**, con perfil ordenado D₁ = (3,6,6,9). Se usa el
plano concreto reproducido en `model("mixed")`. Los soportes
de raíces madre son D₄ (24), E₆ (72) y D₅ en cada bloque
intercambiado (40,40). H1 y D₁ pasan para ese plano; no se
identifica automáticamente cada base de plano con cada
anti-isometría posible.

La construcción toral anterior aplica de nuevo: el E₆ fijo
es primitivo, complemento de determinante 3 e índice de
pegado 3; la diferencia de signo en el complemento es un
coborde de denominador seis; la clase exterior de Kac y
el carácter restante de pegado son los mismos que en la
[prueba anterior](OPUS-E6-REPETICION-HIPERCARGA.md). Los
productos de reflexiones del par y del bloque fijo siguen
siendo los dos A₂ de orden tres: las tres copias de A₂
implicadas son ortogonales y no tienen espacio fijo por el
giro en su suma. La elevación estándar y la conjugación
por corrientes se verifican de la misma manera, ahora en
esta red.

En los ocho desplazamientos se cotejan de nuevo los 48
diccionarios de carga proyectada y espín derecho, N=1,
anomalías de toda la Cartan de rango 14. Coinciden. En la
lectura restaurada hay 42 vectores y cuatro A₂ (dos de
nivel 1 y dos de nivel 2), dos A₁ de nivel 2, cuatro
U(1); hay 320 componentes de Weyl con helicidad elegida,
por sector (132,81,12,83,12,0).

## Criba completa

Se prueban todas las inclusiones no abelianas de color ×
débil a nivel de álgebra, directas y diagonales, con
exactamente el mismo método de caracteres de la nota
anterior. Aquí hay fuerzas SU(2) nativas mezcladas con un
SU(3) del par intercambiado, por lo que sobreviven muchas
más lecturas al primer filtro.

| Filtro | Por desplazamiento | Total (8) |
|---|---:|---:|
| Inclusiones color × débil | 2.096 | 16.768 |
| Índice no abeliano SM | 65 | 520 |
| Compatible con primeros momentos de Y | 50 | 400 |
| Distribución quiral SM de Y exacta | **0** | **0** |

En este caso las relaciones lineales **no bastan**: 400
lecturas pasan los primeros momentos. En todas ellas el
índice de dobletes de color tiene exactamente tres campos
positivos sin conjugado tras cancelar cargas centrales
idénticas, por lo que cada uno exige Y=1/6 individualmente.
Se añaden las tres ecuaciones a los primeros momentos.

Para cerrar las 400 lecturas restantes, se construye el
índice como medida discreta firmada en Y. En cada clase de
representación no abeliana, se resta la medida SM deseada,
con la misma orientación de conjugados usada antes. Después
de resolver las condiciones lineales anteriores, cada
carga es una forma afín racional en unos parámetros
libres reales. Se agrupan las formas idénticas cancelando
multiplicidades opuestas.

Si queda un término de signo positivo, debe igualar en
valor a un término negativo de esa **misma** clase. Para
cada candidato de signo contrario se impone esa igualdad:
- si la diferencia es constante no nula, es imposible;
- si la diferencia tiene coeficiente no nulo, se despeja
  esa variable exactamente y se sustituye en **todas**
  las clases de representación;
- se cancelan las formas idénticas de nuevo y se repite.

La búsqueda es finita y exhaustiva: toda solución real
admite una pareja de signo contrario para cualquier
término no cancelado; cada rama no trivial reduce el número
de variables. No se restringe su norma ni su denominador.
El estado de formas afines restantes que ya se ha
descartado se memoriza (el problema es de existencia,
no de enumerar todas las parametrizaciones originales).
Un estado vacío sería éxito; uno con un término sin
parejas posibles es contradicción. El verificador recorrió
17.594 nodos recursivos en las 400 lecturas y **ninguna**
alcanzó el estado vacío.

Por tanto el representante mixto tampoco da el índice
quiral SM con ningún Y real que conmute con color y débil,
ni tras dar masas perturbativas a pares conjugados
mediante VEV que preserven ese grupo. Esto no es una
exclusión de otras marcas físicas, otras geometrías 6A,
otros desplazamientos/extensiones, cambios de espectro en
módulos o mecanismos no perturbativos.

Reproducción:
`E6_MARK=mixed PYTHONPATH=/ruta/opus-b/src python agents/dot/scripts/opus_e6_repetition_equivalence.py`;
`E6_MARK=mixed PYTHONPATH=/ruta/opus-b/src python agents/dot/scripts/opus_e6_repetition_toral.py /tmp/e6-mixed.pkl`;
`python agents/dot/scripts/opus_e6_mixed_hypercharge.py /tmp/e6-mixed.pkl`.

Siguiente: el representante de una recta con la misma
monodromía 3 (dimensión gauge preliminar 50). No se repiten
las búsquedas de F de Opus sobre su otro representante.
