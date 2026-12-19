# Modelo B · masas u de grado 4/5 y una identidad con F

18 diciembre UTC, sesión 02:07. #605/#612. Sincronización
main 1ddcafb6, dev 1b08d524, Astra 67d5654c, Opus c11bf13,
dot 5797d8b, integración89 dfa4d4c (front-a-11 y
front-b-27); #606 R1470–R1477 revisado, no se duplica
la traza de gauge de ese frente. Aquí se sigue R1183:
levantar los cuatro pares u sin una inserción de W.
Pin de espectro 397ee03. El primer u cúbico y Q
cuártico coexistían en [el soporte de 16](OPUS-B-U-MASA-CONICA.md).

## 1. Los 27 cuárticos u son interacciones no nulas

Las tres filas u39,51,58 con espejo31 tienen nueve
completaciones cuárticas cada una. En cada tupla
(i,31,x,y) fijamos fermiones 0,1 y escalar x en
0,1,infinito. El único cambio de imagen es sobre y,
con H=+e1 y una raíz D4; el coeficiente de corriente
tiene módulo cuadrado 1/2 en cada caso. Los productos
izquierdos L y derechos R (escalados por 36, orden
lexicográfico en los seis pares) son exactamente

```
L = (-48,  6,-30,-30,  6,-48)
R = (-12,-30,-30,-30,-30,-12)
```

La diferencia es entera en cada exponente físico.
El menor margen radial 2+(L+R)/36 es 1/3>0:
aunque el menor corte izquierdo es 4/3, **no hay
polo de factorización sin masa a momento externo cero**;
la integral absoluta converge en 0,1,infinito.

Con las tres posiciones fijadas, el integrando
de la única contribución, salvo constante de fase
y normalización, es

```
|z|^(-5/3) |1-z|^(-5/3) (1-z).
```

El cambio z→1−z conserva la medida y los dos módulos,
de modo que la integral de (1−z) es igual a la de z.
La suma de las dos es la integral del peso positivo.
Por tanto se obtiene exactamente la mitad de la beta
compleja positiva B_C(1/6,1/6), no cero. No se precisa
continuar analíticamente una integral divergente.
Los 27 coeficientes están demostrados no nulos, no
sólo permitidos por una criba.

## 2. Un obstáculo de planitud más fuerte que el de soporte

Para las filas 39,51,58 existe la correspondencia
con las fuentes de materia neutras X=22,32,35:

```
(u_i, espejo31, x, y) ↔ (X_i, 50, x, y).
```

En los 27 casos ambos términos tienen exactamente
los mismos Gram L,R y el mismo bloque de PCO, con
el mismo coeficiente de corriente. Además la suma
de las cargas completas de los dos primeros
exponenciales (izquierda, derecha, H, sectores)
es idéntica en cada pareja. Sus espines y ghosts
externos también coinciden.

Esto importa para las **fases relativas**: en el
representante Cartan de exponenciales libres, el
cociclo ordenado asociativo de la pareja de
fermiones se multiplica primero, y el resto
depende del momento total combinado y de x,y.
Al sustituir los dos primeros exponenciales,
el cociente de cociclos y normalizaciones es una
constante no nula c_i que depende de la fila i,
no del par x,y. La afirmación no requiere igualar
arbitrariamente todas las fases de los vértices.
Es equivalente a fusionar los primeros dos
exponenciales en su único momento de OPE.

La enumeración con los **75 singletes disponibles**
da para X22/32/35 cero fuentes cuadráticas/cúbicas
del superpotencial y exactamente nueve cuárticas
por fuente, todas las de la correspondencia; no
hay otras fuentes de grado cuatro que puedan
cancelarlas. Por tanto a ese grado, para los tres
valores de i,

```
F_(X_i)^(3) = c_i φ50 M_(i,31)^(2).
```

Aquí el superíndice es el número de VEVs en F
o en la masa, no el grado del superpotencial.
Si φ50 es no nulo al primer orden de una
dirección de fondo escalada homogéneamente
y F de materia se anula orden a orden, las tres
masas u de grado cuatro se anulan **incluso si
se permite cancelar fases entre monomios**.
No sólo queda excluida la planitud F estricta
por selección de pesos.

El resultado está condicionado al marco Cartan
del modelo B y al término líder de la expansión
holomorfa. No descarta cancelaciones entre grados
a un punto finito, VEV50 subdominante, otros VEVs
que levanten pares a grado ≥5, ni una masa Q
que no dependa de VEV50. No es un teorema sobre
todos los vacíos de B.

## 3. Salida de grado cinco: otros 54 coeficientes no nulos

Las tres filas u163,168,171 con espejo31 tienen
18 completaciones quínticas cada una. Se fijan
(0,1,2) (dos fermiones y el singlete de sector 3);
se integran los dos singletes restantes. En los
54 casos exactamente dos bloques contribuyen:
R₁=L y R₂=L permutado por (3 4).
L en unidades de 1/36 es

```
(-18,-18,-18,-18,-30,-30,6,6,-30,-30)
```

Los productos de módulos cuadrados de las
corrientes son 1/2 en ambos bloques.
El mínimo corte izquierdo es 7/3>2. Las
integrales diagonales I₁=∫|f|², I₂=∫|g|² son
finitas y positivas, e iguales mediante el
intercambio de las dos variables integradas.
Como f/g no es constante (los exponentes de
la posición fija 1 con 3 y 4 son distintos),
Cauchy–Schwarz estricto da |∫ f ḡ| < I₁.
Coeficientes de igual módulo implican
que los dos bloques no se pueden cancelar
para ninguna fase relativa.

Así todos los 54 quínticos son no nulos en
el modelo, aunque sigue abierta la coexistencia
con un soporte D/F apropiado. Los 54 conjuntos
de tres VEVs son compatibles con 9/50/229/233
sin pares de raíz ni fuentes F gauge-only hasta
grado cinco en el pequeño conjunto forzado.
Esto no es una demostración de planitud: hace
falta completar el soporte para cancelar FI.

El script `agents/dot/scripts/opus_model_b_u_quartic_ward.py`
reproduce la enumeración y los testigos de Gram.
Pruebas dirigidas, no CI completo. Siguiente:
buscar soportes para los quínticos; las masas
de grado 4 ligadas a F ya no son una salida
en el régimen perturbativo con φ50 líder.
