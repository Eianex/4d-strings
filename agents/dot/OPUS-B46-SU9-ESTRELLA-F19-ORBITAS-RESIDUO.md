# W18: nueve órbitas para el residuo lineal

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
La [extracción de polo simple](OPUS-B46-SU9-ESTRELLA-F19-POLO-SIMPLE.md)
tiene 17 candidatos de máscara a terna fija. Para
la **integral real rotada** del residuo común, esos
candidatos se reducen a **nueve funciones que hay que
integrar**. Esto no identifica valores a las mismas
posiciones exteriores ni determina ningún signo
de la suma.

## La simetría axial en la componente saturada

Los dos marcados axiales 11,15 tienen el mismo
estado y el mismo momento interno; los dos son
Ramond sin PCO. Se trabaja con el coeficiente
escalar de la componente de helicidad elegida,
tras retirar el producto espinorial, no con el
signo de intercambio de dos fermiones externos
sin retirarlo.

* En el lado izquierdo, los dos axiales ocupan
  dos filas de un determinante y dos columnas de
  otro (dos inversiones), y el intercambio de sus
  bits transporta la suma de hojas. Es la simetría
  usada en la
  [interpolación axial](OPUS-B46-SU9-ESTRELLA-F19-SEIS-MARGINAL-G4.md),
  que no necesita posiciones reales ni una
  relación entre las ramas.
* En las potencias externas restauradas, las dos
  filas de \(L\) coinciden hacia cualquier otra
  pierna, y lo mismo para \(R\).
  \(L_{11,15}=R_{11,15}=0\).
  Como la monodromía es común, las potencias
  absolutas son simétricas; las holomorfas
  adicionales tienen exponentes enteros \(L-R\).
  Para cada etiqueta intermedia, si se invierte
  la orientación se invierten **dos** diferencias
  con el mismo exponente, de modo que no hay signo.
* En cada asignación derecha de PCO, ninguna
  de las dos axiales lleva corriente. Cada PCO
  en otra pierna ve el mismo exponente cruzado
  entero hacia 11 y 15 (sus cargas \(p,H,\phi\)
  coinciden). Intercambiar 11 y 15 permuta los
  factores; si una corriente está entre las
  dos, se invierten dos potencias iguales y se
  conserva el producto de los signos de inserción.
  Los cociclos PCO–PCO no se tocan.

Así la densidad escalar física es invariante
bajo \(a=(11\,15)\), con jacobiano de área 1
por permutar coordenadas. El verificador
coteja la igualdad de las filas y de los
exponentes cruzados contra cada opción derecha,
y con el pin físico reconstruye la fila izquierda.

## Órbitas de los coeficientes integrados

La [reflexión física](OPUS-B46-SU9-ESTRELLA-F19-REFLEXION-G5.md)
cambia la terna y permuta las ordinarias como
\(b=(3\,7)(11\,15)(16\,17)\).
En la fase rotada \(e^{-i\pi/6}\) conjuga la
densidad completa. Las
[permutaciones \(S_4^3\)](OPUS-B46-SU9-ESTRELLA-F19-PERMUTACIONES-G5.md)
transportan la imagen de la terna de vuelta
a la terna de referencia, sin mover las
ordinarias ni dar signo a la forma-medida.
La norma de 216 razones dobles es compatible
con ambos transportes. Se puede tomar una
partición de unidad equivariante promediando
una partición finita en todo este grupo.
Transportar el bloque completo, menos su
fase global común, conmuta con la extracción
del residuo y con el promedio angular. Para
X/Y deben transportarse también el jet de
norma y los factores de la carta:
esta afirmación **no** iguala los polinomios
holomorfos \(L\) aislados en dos cartas.

Así, en la parte real rotada, \(a\) y \(b\)
actúan como dos involuciones que conmutan sobre
la lista de máscaras. Sus órbitas son:

| representante | multiplicidad | demás máscaras de la órbita |
|---|---:|---|
| \(\varnothing\) | 1 | |
| \(\{3,7\}\) | 1 | |
| \(\{11,15\}\) | 1 | |
| \(\{16,17\}\) | 1 | |
| \(\{3,7,16,17\}\) | 1 | |
| \(\{3,16\}\) | 2 | \(\{7,17\}\) |
| \(\{3,17\}\) | 2 | \(\{7,16\}\) |
| \(\{3,11\}\) | 4 | \(\{3,15\},\{7,11\},\{7,15\}\) |
| \(\{11,16\}\) | 4 | \(\{11,17\},\{15,16\},\{15,17\}\) |

Se multiplica cada contribución **integrada**
por su multiplicidad y por 64
para la órbita de ternas. No se multiplica
además por dos si ya se emparejó por reflexión.
El coeficiente en una geometría exterior fija
sólo se relaciona con su imagen reflejada, no
necesariamente con otro bloque en esa misma
geometría. Los residuos de las nueve
órbitas aún pueden cancelarse entre ellos.

## Los trece pares no cruzados se pueden transportar

Al cambiar el collar de diámetro por la norma racional
de 216 cuartetos, el nuevo peso de forma es el anterior
multiplicado por \(m/\sqrt S\), más un escalar exterior
positivo. Ese cociente es invariante al cambiar la
unidad entre las ramas, y en la carta reducida es
\(1/\sqrt S\). En el [censo de los seis pares C+C](OPUS-B46-SU9-ESTRELLA-F19-CENSO-DOBLE-C.md)
se anula la fila de \(J\) por \(r_1=r_2\); el momento
restante \(K\) tiene signo negativo puntual y conserva
su signo integrado. En los [seis mixtos no cruzados](OPUS-B46-SU9-ESTRELLA-F19-CENSO-MIXTO.md),
\(K_0>0\) y \(0<2K_0+K_1-K_2<4K_0\) se preservan
con cualquier peso puntual positivo. La proyección
derecha a dos momentos reales y los determinantes
exteriores exactos tampoco cambian. Junto al
[AA](OPUS-B46-SU9-ESTRELLA-F19-DOBLES-NORMA-RACIONAL.md),
los trece pares no cruzados conservan la no
anulación de sus respectivos testigos tras integrar
los dos ordinarios **interiores** y la forma.
El [control previo por diámetro](OPUS-B46-SU9-ESTRELLA-F19-DIAMETRO-ORDINARIOS.md)
sigue aplicando porque el nuevo factor de forma es
acotado en toda la carta reducida.

Esto aporta testigos locales para siete de las nueve
órbitas (incluida la terna desnuda), no sus integrales
exteriores. Las restantes son el jet cruzado y CCAA.
Que los siete representantes sean no nulos por
separado en sus testigos no excluye cancelaciones:
ni siquiera se afirma que sus testigos tengan
las mismas posiciones exteriores.

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_residue_orbits.py --verify-left
~~~
