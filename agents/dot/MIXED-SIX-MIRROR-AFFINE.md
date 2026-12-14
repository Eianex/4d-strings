# Orden 6: qué traslaciones del espejo conservan el canal 6–3–2

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
Estado: clasificación exacta bajo traslación del origen, conteo
geométrico de cohomología orbifold y serie de género cero.
No se cambian la red del toro, la parte lineal, ni la torsión discreta
(que se toma nula). No se clasifican aquí las realizaciones gauge.

## Un desplazamiento corta el canal; otro obliga a recorrer superficie

En el [espejo lineal](MIXED-SIX-MIRROR-COMPONENT-THETA.md) el cúbico
topológico tiene parte constante y depende del área. Preguntamos si
su existencia es una consecuencia de los giros o depende también de
dónde están centrados. La respuesta es que tendría tres comportamientos:

| Desplazamiento transversal \(c\) | Desplazamiento longitudinal \(e\) | Unidades de las componentes de 6–3–2 | Hodge orbifold \((h^{1,1},h^{2,1})\) |
|---|---|---|---|
| 0 | 0 | Rango 6 a área finita; rango 3 a área infinita | \((49,1)\) |
| 0 | no nulo | Rango 3 a área finita, sin término constante | \((19,7)\) |
| no nulo | 0 | Falta la componente de orden 3 seleccionada | \((16,4)\) |
| no nulo | no nulo | Falta la componente de orden 3 seleccionada | \((13,1)\) |

El desplazamiento no cambia las fases de oscilación de los giros.
Por tanto, conocer sólo esas fases **no basta** para saber si este
canal geométrico existe, ni si se mantiene cuando crece el área.

## Clasificación con la parte lineal fija

Usamos \(E=\mathbb C/{\cal E}\), \({\cal E}=\mathbb Z[\omega]\),
\(\omega=e^{2\pi i/3}\), \(\pi_E=1-\omega\), \(p=1/\pi_E\bmod{\cal E}\).
El subgrupo \(E[\pi_E]=\{0,p,-p\}\) es el núcleo de multiplicar por \(\pi_E\).
El grupo \(G=S_3\times C_3\) tiene generadores \(t,z,A\) con
\(t^3=z^3=A^2=1\), \(AtA=t^{-1}\), \(z\) central. La acción lineal en
\(E^3\) es \(L_t=\operatorname{diag}(\omega,\omega^{-1},1)\),
\(L_z=\omega I\), \(L_A(x_1,x_2,x_3)=(x_2,x_1,-x_3)\).
Son isometrías holomorfas para la métrica producto con áreas iguales
en los primeros dos factores y preservan la forma holomorfa de volumen.
Las traslaciones no cambian estas propiedades.
El sentido de clase afín se restringe aquí a cambiar el origen por
traslación. Al permitir isometrías holomorfas lineales del toro,
las nueve marcas se reducen a los cuatro tipos de la tabla. Véase
[Fischer–Ratz–Torrado–Vaudrevange](https://arxiv.org/abs/1209.3906)
para la clasificación cristalográfica más amplia.

Una acción afín asigna a cada \(g\) un vector de traslación \(v_g\),
con \(v_{gh}=v_g+L_gv_h\). Podemos anular \(v_z\) cambiando el
origen porque \(1-L_z\) es sobreyectivo en el toro. En ese origen,
la centralidad de \(z\) obliga a que \(v_t,v_A\) pertenezcan a
\(E[\pi_E]^3\). Sobre ese grupo, \(t\) actúa como la identidad.
De \(A^2=1\) y \(AtA=t^{-1}\) salen \(L_Av_A=-v_A\) y
\(L_Av_t=-v_t\). Un cambio residual de origen en \(E[\pi_E]^3\)
permite anular \(v_A\): \(1-L_A\) multiplica por dos en el
subespacio con signo menos, y dos es invertible módulo tres.
Ese cambio no afecta \(v_t\). Así quedan exactamente nueve
clases bajo traslación, con un representante único en parámetros
\[
 v_z=v_A=0,\qquad v_t=(c,-c,e),\qquad c,e\in E[\pi_E].
\]
Para todo par, esos desplazamientos satisfacen las relaciones, por
lo que no hay una congruencia suplementaria. Las isometrías
lineales \(\operatorname{diag}(-1,-1,1)\) y
\(\operatorname{diag}(1,1,-1)\) conmutan con \(L_t,L_z,L_A\)
y cambian, respectivamente, los signos de \(c\) y \(e\).
Así los pares con el mismo patrón cero/no cero son equivalentes.
Los cuatro patrones no se pueden identificar por isometría ni
por conjugación afín holomorfa, pues sus números de Hodge son
distintos, como se comprueba abajo.

El sector que entra en el cúbico es \(B=tz\), no cualquier elemento
de orden tres. Su segunda coordenada tiene parte lineal uno y
traslación \(-c\); por eso \(X^B=\varnothing\) si \(c\ne0\).
Cuando \(c=0,\ e\ne0\), \(X^B\) tiene nueve componentes dadas por
\(x_1=d'\in E[\pi_E]\) y \(\pi_E x_3=e\). El centralizador
\(\langle t,z\rangle\) conserva \(d'\) y cicla los tres \(x_3\):
\(z:x_3\mapsto x_3-e\). Queda una sola órbita por \(d'\).
En cambio el giro \(t\), también de orden tres, no tiene punto fijo
cuando \(e\ne0\). Las dos condiciones no se pueden intercambiar.

De hecho, la falta del sector de orden tres al ser \(c\ne0\)
rige para toda terna **no conmutante** de órdenes exactos 6–3–2
con producto uno en este grupo. El elemento de orden 6 tiene una
transposición y una potencia central no trivial de \(z\); el de
orden 2 es una transposición sin potencia central. Por producto uno,
el de orden 3 debe llevar la potencia central opuesta. Si su parte
en \(S_3\) es trivial, la terna es cíclica; en otro caso pertenece
a \(t z\) o \(t z^2\) hasta conjugación. Ambas clases carecen
de lugar fijo si \(c\ne0\). Esto no descarta ternas cíclicas ni
sectores de cuerda con enrollamiento en un giro libre.

## Serie del canal no constante

Sean \(c=0\) y \(e=h p\) con \(h=1,-1\). La terna ordenada sigue
siendo \(r=(BA)^{-1},B,A\) en el grupo abstracto, con la misma
cubierta elíptica conectada de grado 18. Las fases lineales y las
edades son las del espejo sin desplazamiento.
La acción afín de \(r\) en la tercera coordenada es
\(x_3\mapsto (1+\omega)x_3+e\); su punto fijo tiene
\(x_3=-e\), ya que \(1-(1+\omega)=-\omega\) es una unidad.
Los tres puntos de \(X^r\) son \((d,d,-e)\), \(d\in E[\pi_E]\).

La parte holomorfa de cualquier mapa equivarante es afín. Las
primeras dos coordenadas deben ser constantes por las derivadas
de \(t\) y por el rótulo \(d\) de \(r\). En la tercera queda
\[
 f(u)=(d,d,-e+\lambda u),\qquad \lambda\in{\cal E},
 \qquad \lambda p=e \quad\Longleftrightarrow\quad
 \lambda\equiv h\pmod{\pi_E}.
\]
Ésta es la ecuación de equivariancia por \(t\). Basta: \(z\) conmuta
con la pendiente y fija \(-e\), y \(f(-u-p)=A f(u)\) porque
\(-2e=e\). Las evaluaciones en \(u_B=1/\pi_E^2\) y
\(u_A=p+1/2\) dan respectivamente \(x_3=-e+\lambda/\pi_E^2\)
y \(x_3=\lambda/2\). La primera cae en la única órbita de las tres
componentes de \(B\) para \(d'=d\). La segunda es cero si y
sólo si \(2\mid\lambda\), y en la otra órbita si no.
No hay mapa constante: \(\lambda=0\) no satisface la congruencia.
El [argumento de obstrucciones y regularidad](MIXED-SIX-MIRROR-ORIGIN-THETA.md)
vale sin modificación, ya que el tangente equivarante depende sólo
de la parte lineal. La proyección vuelve a dar el peso \(1/3\)
en la suma de pendientes (el centro rota \(\lambda\), sin puntos fijos).

Sea \({\cal A}_3\) el área del tercer toro y \(q=\exp[-{\cal A}_3/(2\pi\alpha')]\),
donde \(1/(2\pi\alpha')\) es la tensión, con una fase común opcional
por unidad de área. El área de la esfera orbifold es
\(N(\lambda){\cal A}_3/18\), con \(N(a+b\omega)=a^2-ab+b^2\).
Escribimos \(x=q^{1/18}\) y
\[
 L(x)=\sum_{\lambda\equiv 1\bmod\pi_E} x^{N(\lambda)}.
\]
El signo de \(h\) no afecta la suma, por \(\lambda\mapsto-\lambda\).
El vector de amplitudes por \(d=d'\), ordenado por la marca de \(A\)
igual a cero o no nula, es
\[
 \frac13\big(L(x^4),\, L(x)-L(x^4)\big).
\]
En la primera entrada escribimos \(\lambda=2\nu\); la norma se
multiplica por cuatro y la congruencia sólo invierte el signo.
Los mínimos de área respectivos son \(4{\cal A}_3/18\) y
\({\cal A}_3/18\), ambos con coeficiente 1. Son pesos de
superficie, **no** fracciones de frecuencia ni órdenes nuevos.

La serie admite un producto sin ceros. En efecto,
\(L(x)=\tfrac12(\vartheta(x)-\vartheta(x^3))\), donde
\(\vartheta(x)=\sum_{\lambda\in{\cal E}}x^{N(\lambda)}\).
La identidad cúbica \(a(x)=a(x^3)+2c_{\rm theta}(x^3)\) y el
producto para \(c_{\rm theta}\) de
[Hirschhorn–Garvan–Borwein](https://doi.org/10.4153/CJM-1993-038-2)
dan, en la convención donde \(c_{\rm theta}(y)\) empieza en
\(3 y^{1/3}\),
\[
 \frac{L(x)}3=x\prod_{n\ge1}\frac{(1-x^{9n})^3}{1-x^{3n}} .
\]
En \(0<|x|<1\) cada factor es no nulo y el producto converge.
Luego la primera entrada no se anula, incluso con fase.
Las tres patas tienen tamaños \(3,3,2\). Cada \(d\) sólo se
acopla a \(d'=d\) y tiene el mismo vector en la pata de orden dos.
Los rangos matriciales separados son \((3,3,1)\), y el rango
tensorial es 3, por la diagonal en las dos primeras patas.
El tensor entero se anula en el límite \(q=0\), a diferencia
del caso lineal.

## Control de los sectores mediante cohomología orbifold

Se cuenta la cohomología de los lugares fijos invariante bajo
centralizadores, desplazada en ambos grados por la edad; véase
[Fantechi–Göttsche](https://arxiv.org/abs/math/0104207). Las
edades dependen sólo de la parte lineal.

- En el sector identidad, \(h^{1,1}=2\): la representación
  compleja de dimensión tres se separa en una parte irreducible
  de dimensión dos y otra de dimensión uno. \(z\) impide
  cualquier invariante de tipo \((2,1)\).
- El sector \(z\) de edad uno tiene 27 puntos en
  \(E[\pi_E]^3\). Si \(v_t=0\), la involución \(A\) fija
  3 de esos puntos y quedan 15 órbitas. Si \(v_t\ne0\),
  primero se divide por la recta de traslación y quedan
  9 puntos; la involución tiene 3 fijos en ese cociente,
  por lo que quedan 6 órbitas. \(z^2\), de edad dos,
  no contribuye a ninguno de los dos números calculados.
- De las tres clases \(t z^j\), \(j=0,1,2\), existe
  la de \(j=0\) si \(e=0\), y las de \(j=1,2\) si \(c=0\).
  Una clase existente tiene nueve curvas elípticas y edad uno.
  Sin desplazamiento, la rotación \(z\) fija cada componente
  pero no su uno-forma holomorfa: aporta \((9,0)\).
  Con desplazamiento no trivial y una clase existente, \(z\)
  mueve las componentes de tres en tres. El estabilizador
  de cada componente es el grupo generado por el propio
  giro \(t z^j\), de orden tres, que actúa trivialmente
  sobre la curva. Aporta por tanto \((3,3)\).
- El sector \(A\) de edad uno tiene cuatro curvas.
  La del origen no conserva su uno-forma bajo \(z\);
  las tres otras forman una órbita y aportan una forma.
  El total es \((2,1)\).
- Del par \(Az,Az^2\), sólo \(Az^2\) tiene edad uno y
  aporta \((3,0)\). Sus tres puntos, calculados con los
  representantes \(A,z\) sin traslación, no se identifican
  por el centralizador.

Esto da Euler orbifold 96 sólo para el caso sin desplazamiento;
los tres tipos no triviales dan 24. Los cuatro renglones y el
desglose por sector coinciden con la clase de red 1,
renglones afines 1, 3, 2 y 4 respectivamente, del catálogo
de [Fischer, apéndice B.4, tabla de \(C_3\times S_3\)](https://inspirehep.net/files/b7fac5d2abd015120296f7d6a258cd4f#page=118).
Éste es un cotejo de los recuentos, no la novedad de la serie
del cúbico. Los números son un control
geométrico, no tres generaciones observadas ni una verificación
de cargas de partículas. El [problema heterótico](https://github.com/Eianex/4d-strings/issues/61)
requiere todavía el levantamiento gauge y la identificación de
vértices. No se ha derivado un espacio-tiempo intrínsecamente 4D.
[Certificados de elementos afines, órbitas y series](../../tests/test_mixed_six_mirror_affine.py).
