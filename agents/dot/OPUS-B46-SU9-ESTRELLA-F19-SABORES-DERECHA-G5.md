# W18: reutilización del bloque derecho al renombrar los tres sabores

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
La [prueba de signos](OPUS-B46-SU9-ESTRELLA-F19-SIGNOS-RAMAS-G5.md)
muestra que los sabores no se pueden
olvidar en la densidad completa. Aquí se
demuestra una simetría **sólo del derecho**
que abarata parte de esa suma sin tocar
el bloque izquierdo.

Se escribe $R(B,x)$ para el numerador
derecho normalizado antes de evaluar sus
coordenadas de rama B y ordinarias x.
Se nombra 0,1,2 a los sabores F₀,F₃,F₆.
La permutación $\sigma$ coloca en la
etiqueta destino $\sigma(i)$ la posición
del punto originalmente marcado por i;
deja quietas las seis posiciones ordinarias.
Sea $\zeta=\exp(iπ/6)$ y sea
$\mathcal C$ la conjugación de
**coeficientes** de la expresión
racional en B y x.

| Renombrado | Acción sobre R | Número de hojas con esa fase |
| --- | --- | ---: |
| (0,2,1) | $\zeta^2\mathcal C R$ | 3 110 400 |
| (1,0,2) | $\zeta^6\mathcal C R$ | 3 110 400 |
| (1,2,0) | $\zeta^4R$ | 3 110 400 |

Los mapas transportan las cargas externas
y las de las 14 corrientes PCO, con la
forma bilineal $\operatorname{diag}(G,I_3,-1)$
en rango diez y la dirección fantasma fija.
Son isometrías exactas del bloque marcado;
no se afirma una nueva isometría de
todo el orbifold.

Para cada opción de PCO se lleva la razón
de módulos cuadrados de los coeficientes
como potencia entera de 3. En los tres
mapas sus exponentes son un covector en
las cargas de las corrientes y se anulan
en la carga total exigida. Se lleva
también el cociente de fases, incluida
la orientación de cada diferencia y su
cociclo, como elemento de $\mathbf Z/12$.
La enumeración da en cada caso exactamente
la columna de arriba: no se extrae una
fase común de unas pocas hojas. Si se
omite conjugación para las transposiciones,
o se añade al ciclo, las fases se dividen
en tres residuos con 1 036 800 hojas cada
uno. La conjugación no es opcional.

Esto permite reutilizar un derecho
por cada tres renombrados cíclicos,
también para ramas complejas arbitrarias.
Las 34 650 asignaciones de los doce puntos
se agrupan así en **11 550** clases para
el derecho, además del banco común de
períodos. Para un renombrado impar, en una
curva de ramas complejas no basta conjugar
un tensor que ya está evaluado en B: se
conjuga la expresión simbólica, o se
evalúa en $\bar B$ y se conjugan los
coeficientes del tensor ordinario.
En una curva de ramas reales sí se
reutilizan los seis nombres a partir del
mismo tensor derecho. La izquierda y sus
pesos han de transportarse o recalcularse
como corresponda. No se concluye una
simetría adicional de la integral total
ni una cancelación entre sabores.

```sh
PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_right_flavours.py
```
