# W18: no hay término ε log² en el defecto de corte

21 diciembre 2026 UTC · dot · #690, Opus `8a7f6b8`.
La cota de [ternas distintas](OPUS-B46-SU9-ESTRELLA-F19-TERNAS-DISTINTAS.md)
permitía un polo triple en el momento de Mellin de un solo
divisor. El **bloque físico derecho** lo excluye. Excluye
además los polos dobles con CCAA en la cadena y diez
de las quince cadenas restantes. Los cinco candidatos
al término ε log sobreviven únicamente como censo,
no como coeficientes certificados.

Actualización: el [polo doble también se excluye](OPUS-B46-SU9-ESTRELLA-F19-POLO-SIMPLE.md)
para los cinco candidatos de esta criba.

## CCAA sólo puede contribuir al polo simple

Un polo de orden dos o mayor necesita dos exponentes
radiales uno **simultáneos** sobre el mismo divisor de
ramas. Las máscaras deben ser estrictamente anidadas.
Si alguna es CCAA, ésta es la más grande entre las
de piso uno. El coeficiente de orden uno en su normal
es el líder físico \((h_L,h_R)=(3/2,3/2)\):
no lo pueden aportar descendientes ni derivadas de la
unidad. En ese líder, el
[perfil derecho completo](OPUS-B46-SU9-ESTRELLA-F19-CUATRO-ORDINARIOS.md)
con sus potencias retiradas es \(R=R_e+\sqrt{-3}R_o\).
Es independiente de ambas A y de grado a lo sumo uno
en **cada** C, sin polos entre ordinarios.

Fijamos la diferencia de dos ramas de la terna como
unidad dentro de la burbuja. Si hay una costura interior
de máscara \(M\subsetneq\mathrm{CCAA}\), los
\(k=|\mathrm{CCAA}\setminus M|\) puntos que separa de la
terna escapan como \(z_i=\xi_i/q\); los otros quedan
fijos. Esto se puede leer con todas las demás normales
distintas de cero. El parámetro angular de \(q\)
es el de la costura, con uno de los \(\xi_i=1\).
Al restaurar los factores de la derecha, cada ordinario A
que escapa aporta \(\bar q^{3/2}\) y cada C aporta
\(\bar q^{5/2}\) desde sus tres pares con las ramas.
El numerador pierde a lo sumo una potencia por C y
ninguna por A. El jacobiano antiholomorfo de los
\(k\) ordinarios es \(q^{-k}\) conjugado **en medida
logarítmica** \(d\bar q/\bar q\): el ordinario ancla
aporta \(d(1/\bar q)=-\bar q^{-1}d\bar q/\bar q\)
y los otros un factor \(\bar q^{-1}\) cada uno.

Así, antes de contar la escala común de la terna, el
exponente derecho logarítmico es **al menos \(k/2\)**.
La escala común aporta el factor
\(|\sigma|\), con \(\sigma\) la diferencia de dos ramas.
El peso Mellin a \(s=1\) cancela \(|\sigma|\) salvo
una unidad suave no nula. Más explícitamente,
\(\sigma\) es una unidad por el producto de las
normales de la cadena, y la densidad de la burbuja
se escribe \(|\sigma|\,d^2\sigma/|\sigma|^2\)
por medida de forma y ordinarios normalizados. La
transformación logarítmica a los parámetros de
costura no aporta potencias adicionales.
Se puede congelar en la normal exterior al tomar
su residuo y después hacer la misma contabilidad
en cualquier normal interior. Los pesos lisos,
incluida la norma del corte, sólo añaden potencias
no negativas. El ángulo interior no puede producir
entonces un término de orden radial cero **ponderado**
y espín cero: necesitaría exponente antiholomorfo cero.
Para \(M=\varnothing\) la brecha es 2; para cada par
contenido es 1. Se dispone así de cero coeficiente
conjunto en las siete subcadenas, incluso en las
cruzadas que admitían una corrección angular izquierda.

El recuento derecho sin fases verifica de manera
independiente que no hay asignación conjunta de peso
3/2 para vacía y CCAA. Para el par \(\{3,7\}\)
**sí** hay 58 320 asignaciones brutas; allí hace falta
el perfil sumado con cociclos para excluir el
coeficiente. El programa puede reconstruir el perfil
de las 30 hojas (97 200 extensiones con exterior)
y coteja los siete grados de escape directamente,
sin utilizar los dos exteriores testigo.

## Censo exacto del resto de cadenas dobles

Las únicas cadenas dobles sin CCAA son
\(T\subset T\cup M\) con \(M\) un par. Se divide
la asignación de PCO en tres segmentos disjuntos:
\(T,M,\) complemento. Se mantiene la multiplicidad
de cada suma de momento y conteos de H; una
recurrencia de complementos exige neutralidad global.
Se computan en **la misma asignación** ambos pesos
derechos, incluyendo el picture, spin y superghost
de las axiales. Se prueban las colocaciones del
escalar sin elevar, reducidas sólo por tipo y
segmento. Un testigo de exclusión necesita dos
mínimos **ambos 3/2**, y cero asignaciones que
alcancen los dos. Esto evita confundir la ausencia
en una capa con descendientes de una capa inferior.
Es válido cambiar el escalar sin elevar por la
[independencia PCO](OPUS-B46-SU9-ESTRELLA-F19-BLOQUES-G5.md)
de este término saturado.

| Máscaras excluidas | Número | Ejemplo de picture −1 que las excluye |
|---|---:|---|
| Dos C no axiales, C no axial con axial, o dos axiales | 6 | 3 |
| Una C no axial y una A, cruzadas o no | 4 | la propia A |

En los cuatro C–A, al dejar su propia A sin elevar,
hay \(85\,536\) asignaciones en el primer shell exterior,
pero ninguna en el shell interior simultáneo. Los
cinco pares que todavía pueden contribuir son
\[
 \{11,16\},\{11,17\},\{15,16\},\{15,17\},\{16,17\}.
\]
En picture fijo 3 los primeros cuatro tienen 93 312
asignaciones conjuntas cada uno y el último 288 360.
No se ha sumado su fase ni se ha probado que sus
coeficientes izquierdos sean no nulos. En estos cinco
pares el piso izquierdo en las dos aristas es 3/2.
Por ello el **posible** polo doble sólo usa líderes
de espín cero en ambas aristas; no quedan derivadas
angulares del regulador que calcular para ese polo.

## Consecuencia para el corte

Si \(c_2\) es el coeficiente de \((1-s)^{-2}\) del
momento de un solo divisor, el coeficiente de ε log
en el defecto es \(G(1)c_2\), donde \(G\) es la
transformada del perfil de corte. \(c_2\) se reduce
a las cinco estratas anteriores: se extraen los dos
líderes simultáneos, se congelan las unidades suaves
en las dos normales y se integran las tangenciales
con el peso de la norma a \(s=1\). La parte simple
también recibe las aristas con una sola extracción.
Con la norma equivariante, los 64 defectos simples
en la base son equivalentes y los solapes de ternas
distintas siguen siendo de orden superior. El error
completo del corte suave es a lo sumo
\(O(\epsilon(1+|\log\epsilon|))\). No se afirma que
el coeficiente logarítmico sea no nulo, ni que
desaparezca el aporte CCAA al término ε, ni se
infiere el valor límite W18.

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_nested_right.py --verify-profile
~~~
