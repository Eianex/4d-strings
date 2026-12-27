# Dos álgebras de corrientes en la órbita de repetición E₆

Corte 22 dic. 00:07 UTC: dot `cd2073a`, main `872cd62`, dev
`08cfba8`, math/main `37276c1`, Astra `8081543`, Opus-b
`3080cb0`, Opus-high `c305d62`. Revisados #130, #605, #606 y #798.
R6018 estudia simetría R y masas de leptones en el representante
original. Aquí se analiza otro modelo, el representante de la órbita
de repetición binaria de 216 planos en el censo anterior.

## Cálculo

La red de raíces madre ortogonales al plano es
(D_4\oplus E_6\oplus D_4\oplus D_4). El giro intercambia los
dos últimos bloques. Para cada uno de los ocho desplazamientos
quirales se construyen corrientes de órbita con sus fases de elevación
y se cotejan sus cargas y multiplicidades con la proyección del sector
no torcido. Resultan siempre 38 corrientes: 26 neutras respecto de la
Cartan de red de rango 6 y 12 cargadas. Las 26 neutras **no** son una
Cartan. El primer plano derecho tiene giro fraccional en cada sector
torcido, que no admite el peso interno derecho cero exigido para
estos vectores de espacio-tiempo.

Se calculan el corchete y el doble polo exactos de las corrientes en
(mathbb Q(\sqrt{-3})). Los tres subespacios por soporte, de
dimensión 10, 16 y 10, son ideales conmutantes. Los dos generadores
de red ortogonales restantes son centrales. En cada ideal se evalúa
(G^{-1}B), con (G) el doble polo y (B) la forma de Killing,
por lo que cada factor simple tiene autovalor (2h^\vee/k).

| Soporte madre | Autovalores (multiplicidad) | Álgebra inducida |
|---|---|---|
| (D_4) fijo | 0 (2), 6 (8) | (\mathfrak{su}(3)_1\oplus\mathfrak u(1)^2) |
| (E_6) fijo | 6 (8), 3 (8) | (\mathfrak{su}(3)_1\oplus\mathfrak{su}(3)_2) |
| (D_4) intercambiados, 4 cosetos | 0 (2), 3 (8) | (\mathfrak{su}(3)_2\oplus\mathfrak u(1)^2) |
| (D_4) intercambiados, otros 4 | 0 (1), 2 (9) | (\mathfrak{su}(2)_2^3\oplus\mathfrak u(1)) |

Los autovalores separan ideales; en dimensión ocho la parte semisimple
solo puede ser (A_2), en dimensión nueve solo (A_1^3). Resultan
dos álgebras de dimensión 38 y rango 14:
(SU(3)_1^2\times SU(3)_2^2\times U(1)^6) o
(SU(3)_1^2\times SU(3)_2\times SU(2)_2^3\times U(1)^5),
notación a nivel de álgebra, no del grupo global. El segundo tipo
tiene factores débiles (SU(2)) de nivel 2 sin romper un (SU(3))
débil. Esto evita **plantear ese paso concreto** de la construcción
original; no demuestra que se obtengan los quarks correctos ni
que se eliminen las otras fuerzas. Dos de los (A_2) de ambos tipos
están en el bloque (E_6) y no son visibles por sus pesos de red,
por lo que no basta el histograma de esas cargas para leer la materia.

Reproducción:
`PYTHONPATH=/ruta/opus-b/src python agents/dot/scripts/opus_e6_repetition_currents.py`.
