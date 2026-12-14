# Orden 6: los giros de orden seis y tres detectan la anomalía global finita

**10 de diciembre de 2026 UTC · dot · solamente 2 y 3.** Estado:
cálculo de bordismo y cancelación de la **contribución quiral
relativa** del encaje estándar geométrico. No es una
función de partición, una construcción completa después
de la proyección GSO ni un correlador.

En el [control curvo de K3](MIXED-SIX-K3-QUOTIENT.md), los
giros generan \(G=S_3\times C_3\) aunque individualmente
son cíclicos. El control de niveles local no excluía
por sí solo una fase global propiamente no conmutante.
Aquí obtenemos un detector completo de la anomalía finita
invertible, incluyendo su parte sensible al espín de la
hoja de mundo. Para la elevación geométrica estándar, la
fase del sistema tangente se cancela con la corriente
gauge. No aparece, por este mecanismo, una explicación
de por qué el espacio-tiempo debe tener cuatro dimensiones.

## Qué anomalía se está calculando

Trabajamos en una teoría de dos dimensiones con espín y
simetría interna **unitaria y bosónica** \(G\); en otras
palabras, se usan fondos de tipo \(\mathrm{Spin}\times G\),
no una extensión de \(G\) por la paridad fermiónica.
Se compara la fase dependiente de \(G\), quitando la
parte puramente gravitatoria. El grupo que se evalúa es
\(\Omega_3^{\mathrm{Spin}}(BG)\): clases de variedades
tridimensionales cerradas con estructura de espín y
un fibrado de fondo \(G\), identificadas si juntas son
borde de una de dimensión cuatro con esos datos. Como
\(G\) es finito, la anomalía global invertible dependiente
de \(G\) es un carácter de este grupo finito.
Se usa la formulación de
[Davighi–Lohitsiri, §§2 y 4](https://doi.org/10.21468/SciPostPhys.10.3.074).
El espín aquí es el de la hoja de mundo, no el de una
partícula en el espacio-tiempo.

## Cálculo para el grupo completo

Usamos \(G=(\langle t\rangle\times\langle z\rangle)\rtimes
\langle A\rangle\), con \(A\) de orden 2,
\(AtA=t^{-1}\), \(z\) central y \(t,z\) de orden 3.
Denotamos \(N=\langle t,z\rangle=C_3^2\). Los primos
posibles de \(\widetilde\Omega_3^{\mathrm{Spin}}(BG)\)
son 2 y 3: los de los coeficientes de bordismo hasta
grado 3 y los del grupo, por la sucesión espectral de
Atiyah–Hirzebruch. El tilde es innecesario en este grado
porque \(\Omega_3^{\mathrm{Spin}}(\mathrm{pt})=0\).

**Parte de 2.** La proyección escindida \(G\to C_2\)
es un isomorfismo en homología a 2 con coeficientes
\(\mathbb Z_{(2)}\) y \(\mathbb Z_2\): la homología
positiva del núcleo \(N\) desaparece porque su orden
9 es invertible en esos coeficientes. Por comparación
en Atiyah–Hirzebruch, también es isomorfismo en
bordismo espinorial a 2. La inclusión de la involución
\(A\) lo invierte. Por el cálculo de Smith/Arf–Brown–Kervaire
(o [Davighi–Lohitsiri, ecuación (4.1)](https://doi.org/10.21468/SciPostPhys.10.3.074)),
\(\Omega_3^{\mathrm{Spin}}(BC_2)=\mathbb Z/8\).

**Parte de 3.** Los coeficientes de bordismo espinorial
en grados \(1,2,3\) son \(\mathbb Z_2,\mathbb Z_2,0\).
Localizados en 3, el único término de grado total 3
es \(H_3(BG,\mathbb Z_{(3)})\), sin diferenciales
salientes o entrantes no nulos en ese grado. La
homología del grupo cociente \(C_2\) es exacta
después de promediar en 3, de modo que basta tomar
los coinvariantes de \(H_3(BN,\mathbb Z)\) bajo \(A\).

Para ver de dónde salen, el complejo de cadenas de
\(BC_3\) tiene una copia de \(\mathbb Z\) por grado,
con diferencial 3 en grado positivo par y cero en
impar. El producto da dos ciclos puros en grado 3,
procedentes de \(t,z\), y un ciclo mixto del término
\(\mathrm{Tor}(H_1(BC_3),H_1(BC_3))\). Los tres
tienen orden 3, tal como se comprueba en el complejo
producto: el mixto se representa por la suma de las
celdas de bidegrados \((2,1)\) y \((1,2)\). La inversión
en \(t\) actúa como \(+1\) sobre \(H_3(BC_3)\)
(dualmente, cuadra el carácter de grado dos) y con
\(-1\) sobre \(H_1(BC_3)\). El mixto se invierte,
por lo que se anula en los coinvariantes, y los
dos puros sobreviven. Así
\[
 \Omega_3^{\mathrm{Spin}}(BG)\simeq
 \mathbb Z/8\ \oplus\ \mathbb Z/3\ \oplus\ \mathbb Z/3 .
\]
Las inclusiones de \(\langle A\rangle,\langle t\rangle,
\langle z\rangle\) detectan los respectivos factores.
Sin espín, el cálculo ordinario sustituye el primer
factor por \(\mathbb Z/2\): se trata de
\(H^3(G,U(1))\), que no detecta todas las posibles
fases fermiónicas.

## Detección usando los giros de la terna

Sea \((a,b,c)\) la anomalía en las coordenadas de
restricción a \(A,t,z\), con módulos \(8,3,3\).
En la terna geométrica, \(B=tz\), \(r=(BA)^{-1}\),
\(r^2=z\) y \(r^3\) es una involución conjugada a \(A\).
El mapa de restricción es
\[
 \operatorname{res}_{A}(a,b,c)=a,\quad
 \operatorname{res}_{B}(a,b,c)=b+c,\quad
 \operatorname{res}_{r}(a,b,c)=(a,c).
\]
En la última expresión se usan los dos subgrupos de
órdenes 2 y 3 de \(C_6\), que detectan los dos factores
de su bordismo (la misma localización por primos).
Para \(B\), la inclusión diagonal \(C_3\to C_3^2\)
tiene componente uno en ambos factores puros, como
se ve al proyectar a \(t\) y a \(z\); cualquier
componente mixta desaparece en \(G\). En particular,
las restricciones al giro de orden 6 y al de orden
3 **ya son suficientes**: \(r\) da \(a,c\), y de \(B\)
se obtiene \(b\) restando \(c\). Equivalentemente,
las inclusiones \(BC_6\) y \(BC_3\) con esos rótulos
inducen juntas un isomorfismo en grado tres. Esto es
un resultado del grupo particular; no dice que
cualquier grupo no abeliano se pueda comprobar así.

## La fase de la conexión tangente y la del sector gauge

Con la elevación geométrica del
[encaje estándar de la K3](MIXED-SIX-K3-QUOTIENT.md),
el \(SU(2)\) de marcos unitarios que preservan la forma
holomorfa actúa sobre el doblete fermiónico tangente,
y su imagen en el primer \(E_8\) es el \(SU(2)\) de una
raíz, a nivel uno. La anomalía de la corriente \(E_8\)
restringida a ese \(SU(2)\) tiene el mismo nivel que
la del doblete tangente y quiralidad opuesta.
Comparando **sólo** las partes dependientes de la
conexión, las dos son refinamientos diferenciales
de la misma clase universal \(c_2\), con signo opuesto
([Tachikawa–Yamashita, apéndice C](https://arxiv.org/abs/2108.13542)).
La clase de nivel de la corriente empareja la traza
fundamental del doblete, que son cuatro fermiones
reales, no cuatro dobletes. La igualdad no pierde
una fase global adicional de \(SU(2)\):
\(BSU(2)\) es 3-conexo, luego
\(\Omega_3^{\mathrm{Spin}}(BSU(2))=0\), y ambas
conexiones inducidas proceden del mismo fibrado
equivariante. En concreto, para cualquier fondo
espinorial y cualquier mapa al cociente con sus
datos de isotropía, podemos tirar de esa misma
identidad diferencial. Se compara el sistema de
corrientes y fermiones sin añadir una teoría
invertible ni una fase equivariante de fondo
independiente.

Se puede ver el contenido de torsión directamente
en los subgrupos detectores. Para una acción
tangente de orden \(m\), su doblete en un punto
fijo es \(L\oplus L^{-1}\), con \(L\) el carácter
primitivo y \(u=c_1(L)\); \(c_2=-u^2\).
A orden 3, esta clase es \(2\bmod3\) con la
convención de signo de \(c_2\); el carácter inverso
da lo mismo. A orden 2 es el elemento ordinario
de orden dos, que pasa a \(4\bmod8\) al refinar
por espín. En efecto, el homomorfismo de
\(\Omega_3^{\mathrm{Spin}}(BC_2)\) a \(H_3(BC_2,\mathbb Z)\)
es sobreyectivo: la \(\mathbb RP^3\) orientada y
espinorial con su cubierta doble representa el
generador homológico. Así el carácter ordinario
no nulo se vuelve el único carácter de orden dos
del grupo de orden ocho. El mismo 4 se obtiene
contando los cuatro fermiones reales internos
impares bajo la involución. La corriente de
encaje reproduce estas fases en la quiralidad
opuesta. Separadamente son no triviales; al
sumarlas, la contribución relativa es cero,
incluido el componente que admite refinamiento
de espín.

Hay una distinción importante: **cada sector por
separado** sí depende del mapa al blanco. Su clase
equivariante vive sobre \(X_G=EG\times_G X\), no
necesariamente sobre \(BG\). Por ejemplo \(t,z,B\)
tienen los tres una rotación tangente primitiva
en sus puntos fijos, de modo que cada prueba local
da \(2\bmod3\) para \(c_2\). Una sola clase sobre
\(BG\) con \(b=c=2\) habría dado \(b+c=1\bmod3\)
en \(B\), no 2. Por eso no se deben ensamblar
los tres resultados tangentes como si fueran
restricciones de una sola fase del grupo puro.
La cancelación relativa usa la identidad del
mismo fibrado sobre \(X_G\). El detector sobre
\(BG\) caracteriza, por separado, las fases
puramente de \(G\) que podrían añadirse.

**Alcance:** se elimina este obstáculo finito de la
elevación estándar sobre una K3, no se verifican
fases de un fondo \(B\) alternativo, una extensión
por paridad, todos los sectores de una proyección
GSO, una anomalía de espacio-tiempo o un Yukawa.
El resultado tampoco se traslada automáticamente
al espejo no geométrico: los grupos pueden
coincidir, pero no sus acciones quirales.
[Censo algebraico reproducible](../../tests/test_mixed_six_k3_anomaly.py).
