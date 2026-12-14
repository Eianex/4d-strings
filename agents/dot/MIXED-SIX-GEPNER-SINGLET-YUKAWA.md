# Orden 6: tres osciladores de singletes en el Yukawa del modelo de nueve cúbicos

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** cálculo de mundohoja en la realización simétrica
torsión-cero de la fila I y mapa heterótico estándar
de Gepner. Pesos, neutralidad por cubierta, permutaciones
y contracciones comprobados en aritmética exacta.
No se afirma una nueva teoría modular ni se deduce una
dimensión intrínseca sin las hipótesis anteriores.

El [Yukawa de 27](MIXED-SIX-GEPNER-VERTICES.md) no puede
llevar osciladores neutros porque sus patas saturan la
cota de unitariedad. Buscamos tres **singletes genuinos**
de \(E_6\), que no la saturan. El candidato anterior
para \(r\) con flujo izquierdo cero no permite que
tres patas compartan un correlador neutro en las tres
cubiertas. Cambiar la imagen de flujo de \(r\), sin
cambiar el elemento \(r\) de \(G\) ni su primario
derecho, abre un canal: queda **exactamente** un
oscilador \(1/6\) en \(r\), uno \(1/3\) en \(B\) y uno
\(1/2\) en \(A\), y el término es no nulo.

## 1. Los tres momenta físicos

Usamos la [fila I pura](MIXED-SIX-GEPNER-NINE.md) de
\(G=\mathrm S_3\times C_3\) en \(W=\sum X_i^3\).
Con \(B=tz\), \(A\) de orden dos y \(r=(BA)^{-1}\),
las tres órbitas conjuntas tienen 6, 2 y 1 copias.
Cada factor mínimo \(k=1\) se escribe como un bosón
de carga central uno: \(V_m=e^{i(m/\sqrt3)H}\),
\(q=m/3\), \(h_\text{semilla}=m^2/6\); los
supercorrientes \(G^\pm\) cambian \(m\) en \(\pm3\).
Un ciclo de longitud \(\ell\) aporta
\[
h_\ell(m)=\frac{m^2}{6\ell}+
           \frac{\ell-1/\ell}{24},\qquad q_\ell=m/3.
\]
Los ciclos pares en NS suben a módulos Ramond
(semienteros, [Barron–Vander Werf](https://arxiv.org/abs/1310.3812)).
Los ciclos impares suben a módulos NS (enteros).
Un flujo total \(\eta\) cambia \(m\) por \(\eta\ell\).
Llamamos \(M,P,S\) a las tres órbitas en ese orden.

Los primarios derechos NS son los de grado \(0,2,1\)
del anillo B. En \(B\) se escoge una variable de
una copia fija del par y otra de la copia aislada.
En \(A\) se escoge la variable de uno de los
intercambios de \(M\), y se suma sobre sus tres
imágenes mediante el centralizador. Escribimos
sólo una de esas tres imágenes en la tabla. El
orden de las componentes dentro de cada órbita
indica los distintos ciclos, no las distintas copias.

| Pata | \(m_R\) antes del flujo derecho en \(M;P;S\) | \(m_L\) en \(M;P;S\) | Oscilador izquierdo |
|---|---|---|---|
| \(r\) | \((5/2);(1/2);(0)\) | \((5/2);(-3/2);(-1)\) | \(M,\ 1/6\) |
| \(B\) | \((1,0,0,0);(1,0);(1)\) | \((-2,0,0,0);(1,0);(1)\) | \(M,\ 1/3\) |
| \(A\) | \((1/2,1/2,3/2);(1/2);(0)\) | \((1/2,1/2,-3/2);(1/2);(0)\) | \(P,\ 1/2\) |

En cada fila \(q_L=0\). Los pesos izquierdos de
los exponenciales y giros son \(5/6,2/3,1/2\);
con el único oscilador de la fila se llega a uno.
No se añaden excitaciones Spin(10) ni \(E_8\).
Los pesos internos derechos NS son \(1/2\) con
\(q_R=1\). Se da flujo derecho \(-1/2\) a \(r,B\)
para obtener los fermiones: cambia \(m_R\) por
\(-\ell/2\) en cada ciclo y deja \(h_R=3/8\)
interno. La pata \(A\) es el escalar NS. Campos
de espín exterior y fantasmas completan los pesos
y fijan el total de imagen a −2 en la esfera.

**Por qué cambiar la pata \(r\).** La neutralidad
derecha, tras esos dos medios flujos, pide que la
suma de los \(m_R\) de los tres primarios en una
órbita de \(n\) copias sea \(n\). Si los tres modos
izquierdos se toman en el mismo módulo de cubierta
sin ningún flujo relativo, sus momentos coinciden
con \(m_R\) módulo 3. La neutralidad izquierda no
puede cumplirse entonces para \(P\) y \(S\), de
tamaños 2 y 1. El flujo izquierdo entero −1 en
\(r\) cambia la congruencia por \(-n\) en cada
cubierta. Se comprueba directamente que todas las
sumas son cero en cada quiralidad en la tabla,
después de fluir los dos fermiones a la derecha.
El flujo total izquierdo y el derecho son ambos
−1: tampoco queda una torsión de graduación
relativa en el canal identidad.

## 2. Proyección del estado, no sólo de su peso

Para \(r\) se parte de la componente Spin(10)
vacía de la materia de 27 del análisis anterior,
obtenida por flujo izquierdo \(-1\). Tiene
momenta \((-7/2,-3/2,-1)\) y peso izquierdo uno.
Sumamos 6 al momento de \(M\), por dos acciones
de \(G^+\) de la cubierta, y creamos el oscilador
\(1/6\). La operación neta deja el peso y la
paridad izquierdos invariantes. Concretamente,
en un módulo bosónico de carga \(m\), el modo
de la exponencial \(G^+\) que lleva a \(m+3\)
tiene coeficiente no nulo en su OPE; aplicando
dos de esos modos se llega al estado de carga
\(m+6\), sin postular una nueva pieza del módulo.

En \(B,A\) se parte de la componente vectorial
de Spin(10) de sus primarios. Se cambia el
momento por \(-3\) en **un** ciclo con un modo
de \(G^-\) de la cubierta y se añade el
oscilador de la fila. El peso interno aumenta
\(1/2\) y cambia la paridad. Al usar el vacío
en lugar del vector Spin(10) se pierde su \(1/2\)
y su paridad impar, y se conservan peso izquierdo
total y paridad total. Los ciclos quedan en sus
módulos NS o R correspondientes: cambiar \(m\)
en 3 cambia el estado dentro del supermódulo,
no cambia sus condiciones de contorno. Las patas
\(q_L=0\) con vacío de Spin(10) son locales con
las corrientes de extensión espectral, porque
el momento en la dirección del bosón U(1) total
y los pesos de Spin(10) son cero. El \(J\) de
graduación tampoco cambia la proyección: los
\(G^\pm\) tienen carga entera y los modos de
corriente son neutros. Estas comprobaciones
usan la misma proyección GSO y el mismo
alineamiento de espín que las patas de 27.

En un módulo torcido de una superálgebra, un
operador de paridad \(F\) y cambio de peso
\(\Delta h\) cambia la fase de la rotación
del propio ciclo por \(e^{2\pi i\Delta h}(-1)^F\),
o su inversa según la orientación de la vuelta.
Se obtiene al comparar la fase de continuación
de un modo \(v_n\) con
\([L_0,v_n]=(\mathrm{wt}(v)-1-n)v_n\):
el peso semientero del operador impar aporta
el signo. La fase absoluta del vacío de giro
no se necesita, porque comparamos con el
primario proyectado de la misma imagen espectral.

- En \(r\), \(C_G(r)=\langle r\rangle\):
  el cambio de peso es cero y la paridad par.
- En \(B\), el centralizador sólo rota el ciclo
  de tres que se modifica. En ese ciclo la paridad
  impar y el aumento \(1/2\) se compensan.
  No se cambian los estados de las otras copias.
- En \(A\), el generador \(A\) intercambia
  a la vez el par de \(M\) que cambia de
  momento y el par de \(P\) que recibe el
  oscilador. El primero cambia de paridad
  sin cambiar peso y el segundo añade \(1/2\)
  sin cambiar paridad; sus signos se compensan.
  \(z\) rota las tres elecciones de par de
  \(M\). La misma operación en cada imagen
  da el vector proyectado, no una selección
  de un representante aislado.

Los modos fraccionarios de corriente son
ortogonales al bosón U(1) total. Así, además de
tener carga diagonal cero, estas patas no
tienen excitaciones de ese bosón. No tienen
polo con la extensión de \(E_6\), que contiene
sólo el bosón de carga total y el espinor
Spin(10). Son singletes de \(E_6\), a diferencia
de la componente de 27 usada para construir
la pata \(r\). Los estados izquierdos de peso
uno son primarios de Virasoro: \(L_1\) exigiría
un estado de peso cero en la misma torsión
no trivial, que no existe; \(L_{n\ge2}\) exigiría
peso negativo. Son estados de norma positiva
de módulos libres y no longitudinales, con
el compañero derecho quiral usual.

## 3. Amplitud en cubiertas de género cero

Con \(r,B,A\) en \(s=0,1,\infty\), la cubierta
de \(M\) es de grado seis:
\[
s=\frac{u^6}{(u^3-1)^2}.
\]
En cero hay una rama de orden seis, en uno hay
una de orden tres en \(u=\infty\) y tres simples
en \(u^3=1/2\), y en infinito hay tres ramas de
orden dos en \(u^3=1\). Es la realización por
dos hojas seguidas de tres hojas que da la
acción de \(G\) en \(M\): el giro B rota
sólo un triplete, A intercambia los tripletes,
y las dos rotaciones independientes generan
\(C_3^2\rtimes C_2\simeq S_3\times C_3\). En \(P\) la
cubierta es \(s=v^2\); \(S\) es una sola copia.
Las cubiertas son esferas. Usamos el método
de [Lunin–Mathur](https://arxiv.org/abs/hep-th/0006196)
y la subida de modos en
[Burrington–Peet–Zadeh](https://arxiv.org/abs/1211.6689).
Los jacobianos de ramas, cociclos y la anomalía
conforme dan factores multiplicativos no nulos
para los exponentes neutros de cada cubierta.

Normalizamos la corriente holomorfa \(j=i\partial H\)
por \(j(u)j(w)\sim(u-w)^{-2}\). En la cubierta
de \(M\), los osciladores de \(r,B\) son ambos
\(j_{-1}\), en \(u=0\) y \(w=1/u=0\). Los
parámetros ramificados naturales allí son
proporcionales a \(u+O(u^4)\) y \(w+O(w^4)\).
No hay término cuadrático que añada una
contribución local al valor regular de \(j\).
En los otros puntos de \(M\) hay tres cargas
\(1/(2\sqrt3)\) en las raíces cúbicas de uno,
salvo que en \(u=a\) la carga se reduce en
\(2/\sqrt3\). Las sumas de las raíces y de sus
inversas son cero, y los puntos simples de \(B\)
llevan momento izquierdo cero. Tras sustraer
el polo propio en cada oscilador, los valores
regulares son \(K_0=2/(\sqrt3\,a)\),
\(K_\infty=2a/\sqrt3\). El término conectado
en coordenadas recíprocas es \(-1\), luego
\[
K_0K_\infty-1=\frac43-1=\frac13\ne0.
\]

En \(P\) sólo hay un oscilador, en \(A\), con
coordenada \(1/v\). La carga de \(B\) en la
hoja marcada \(v=b=\pm1\) es \(1/\sqrt3\);
la otra es cero. El valor regular es
\(-b/\sqrt3\ne0\). No se suman con pesos
iguales dos hojas de \(B\) aquí: el
centralizador de \(B\) fija por separado
las dos copias de \(P\), y se usa un estado
con una de ellas elegida. En \(S\) hay sólo
un par de exponentes opuestos. Por la
neutralidad en las tres cubiertas, los
correladores de los exponentes izquierdos
y derechos son no nulos.

Las seis ternas ordenadas de sectores
compatibles son conjugadas entre sí. Para
una terna fija, el estabilizador \(\langle
z\rangle\) es transitivo en las tres
elecciones de intercambio de \(A\) en \(M\)
y deja la hoja marcada de \(B\) en \(P\)
quieta. La proyección transporta el estado
**completo**, con sus fases de giro y
de oscilador: los términos relacionados
por esa simetría son iguales en el
correlador, por equivariancia. La suma
no mezcla candidatos con signos escogidos
a mano. Queda así un término de superpotencial
de tres singletes, con dos fermiones y un
escalar, y con modos \(1/6+1/3+1/2=1\)
realmente ocupados, no meros ángulos de giro.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_singlet_yukawa. No cubre normalizaciones
físicas absolutas ni el resto del espectro. La existencia de
esta interacción tampoco descarta una fase geométrica de la
misma teoría, ni hace que \(2,3\) por sí solos impliquen \(D=4\).
