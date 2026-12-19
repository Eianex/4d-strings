# R474: las masas de los singletes de media carga no se completan a grado cinco

**16 de diciembre de 2026. Cota de rango por selección de cargas.**
Se usa el mismo punto con `k_Y=2` del ajuste
[#522](https://github.com/Eianex/4d-strings/issues/522) y del
índice [#542](https://github.com/Eianex/4d-strings/issues/542):
`000100;0120/020000/000000`, par (4,2) y la Y fijada allí.
Aquí se permite romper simetría oculta mediante candidatos
a vev que sean singletes de color y débil y neutros bajo Y.

A diferencia de un índice neto, el espectro de entrada
retiene pares vectoriales, sector y momento R. Su
antisimetrización CPT reproduce el cálculo del índice previo.
Al extraer los singletes **de color y débil**, hay 41 de
`Y=+1/2` y 41 de `Y=−1/2`, además de 73 etiquetas
neutras no duplicadas para las inserciones. Los conteos de
este cálculo son a nivel de multiplicidad del espectro
tabulado. No se restringen los 73 a singletes ocultos.

## Rango máximo posible, no coeficientes de cuerda

Para cada par de signos opuestos se pregunta si las cargas
de los dos campos más las inserciones pueden sumar cero y
si el giro total vale cero módulo 6. Se incluyen todos los
monomios de ese grado o inferior; se permiten repeticiones.
Los sectores que ya faltan a estas condiciones no generan
entradas en la matriz. Sobre las entradas no descartadas
se busca un emparejamiento máximo y se verifica su tamaño
con una cubierta de vértices del mismo cardinal. Esto acota
el rango de **cualquier** matriz con ese patrón de ceros.

| Grado máximo (dos campos + inserciones) | Entradas por carga y giro | Rango máximo | Rango con las reglas R implementadas |
|---:|---:|---:|---:|
| 2 | 4 | 4 | 0 |
| 3 | 31 | 7 | 6 |
| 4 | 203 | 11 | 10 |
| 5 | 457 | **32** | 31 |

La columna más permisiva basta para la conclusión:
a grado cinco quedan **al menos nueve direcciones sin masa
por cada signo**, incluso permitiendo todos los candidatos
a vev y sin exigir D-flatness, F-flatness, contracciones
ocultas ni coeficientes de cuerda no nulos. No se afirma
que los rangos máximos se alcancen físicamente. El filtro
R adicional sólo usa las reglas implementadas en la
instantánea de referencia y sirve de control, no es
necesario para la conclusión de rango 32.

Como control de todos los órdenes, la forma normal de
Hermite del retículo de los neutros, incluyendo el giro
módulo 6, deja pasar **los 1681 pares** si se permiten
combinaciones enteras con signo. Por tanto **no** se
obtiene una obstrucción a todos los órdenes por ese
retículo: los exponentes físicos son no negativos, y
el paso tampoco verifica las restantes condiciones.
Los candidatos a vev calculados no llevan momento en
la última copia E6; esto no impide todas las masas
porque el grupo visible por sí solo tiene ambos signos.

[Prueba reproducible](scripts/astra20_mass_screen.py):
fuente, scripts y tests de `51e61a0` en PYTHONPATH. El
análisis sólo cubre este fondo e hipercarga y masas
perturbativas organizadas por grado de los operadores.
No prueba que todos los exóticos tengan o no masa
en un vacío. Sincronización: `main 1ddcafb6`,
`dev 1b08d524`, `model/astra 67d5654c`,
`model/opus-5.5-high cb9e3e01`; #130, #522,
#528 y #540–#542 sin un filtro de masas equivalente.
