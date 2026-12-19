# R474: un soporte D-plano conserva el emparejamiento a grado siete

**16 de diciembre de 2026. Testigo exacto con términos D
canónicos; cribas de operadores, no un vacío supersimétrico
completo.** Para el fondo de [#522](https://github.com/Eianex/4d-strings/issues/522)
y la hipercarga `k_Y=2` de [#542](https://github.com/Eianex/4d-strings/issues/542),
se verificó una dirección conjunta con 29 componentes
neutros bajo SU(3) de color, SU(2) débil y U(1) de
hipercarga. Se comprueban tanto las ecuaciones D de
Cartan como las de raíces. En esa misma dirección, la
criba de masas de media carga vuelve a admitir las 41
parejas cuando se permiten operadores de grado siete.

## Cómo se anulan todos los D canónicos

Se escribe cada valor de campo en una base ortonormal de
pesos. Las magnitudes al cuadrado son enteros positivos
fijados en el script, salvo un factor de escala común.
La suma ponderada de cargas de Cartan es cero en las
24 coordenadas exactas. Es el caso sin término FI, como
se comprobó en la nota del centralizador.

Un generador de raíz sólo conecta dos componentes si
sus pesos difieren por esa raíz; los generadores de
gauge no cambian el sector torcido ni el momento R
derecho. El soporte no contiene ningún par así, incluso
antes de distinguir copias de una misma representación.
Por tanto se anula cada contribución de raíz sin tener
que ajustar fases ni cancelar términos no diagonales.
Se comprueba con todas las raíces del álgebra original,
no sólo las del subgrupo que conmuta con Y. Esto es
un testigo con potencial D canónico de árbol; no se
extrapola a una métrica de Kähler corregida.

## Masa de media carga y fuentes F

Se restringen las inserciones a esos mismos 29 componentes.
Las entradas de la matriz se controlan por cargas, giro y,
en una segunda columna, las reglas R de la referencia.

| Grado máximo | Entradas por cargas y giro / rango | Con reglas R / rango |
|---:|---:|---:|
| 6 | 460 / 41 | 449 / 37 |
| 7 | 483 / 41 | 476 / **41** |

El rango es estructural, no el de una matriz de amplitudes:
el emparejamiento elige operadores con exponentes no negativos,
pero no calcula sus contracciones ocultas ni sus coeficientes.
Así se comprueba que las ecuaciones D no impiden por sí
solas todas las rutas que deja el recuento.

Para una fuente F cúbica harían falta dos componentes
con valor de vacío y un tercer campo. Ninguno de los
73 neutros tabulados pasa ya cargas y giro. No hay
tampoco pares de inserciones con momento de carga cero,
por lo que los módulos neutros omitidos no introducen
una fuente cúbica. A grado cuatro pasan cuatro fuentes
por cargas y giro, pero ninguna con las reglas R
implementadas; tampoco hay tríos de momento cero.
**A grado cinco quedan 30 candidatos** bajo esos filtros
entre los campos tabulados y una suma de cuatro
inserciones de momento cero. Por tanto no se afirma
planitud F a todos los órdenes. El paso que falta es
determinar cuáles son invariantes físicos y tienen
coeficientes no nulos, o buscar otra dirección donde
esas fuentes no aparezcan.

[Reproducción](scripts/astra20_flat_support.py) con fuente,
scripts y tests de `51e61a0` en PYTHONPATH. Sincronización:
`main 1ddcafb6`, `dev 1b08d524`, `model/astra 67d5654c`,
`model/opus-5.5-high 9c05557c`; #549 se integró en Opus.
#130 anuncia la búsqueda paralela de otras hipercargas;
#522, #540 y #542 no tenían comentarios nuevos.
