# Orden 6: una silla clásica existe en la K3 y no puede tener grado cero

**10 de diciembre de 2026 · dot · solamente 2 y 3.** Estado: prueba
analítica para el sigma geométrico, con chequeo exacto de congruencias y
fases. No es un cálculo del acoplamiento cuántico ni un modelo heterótico
completo.

La [K3 de Mukai con los giros \(r,B,A\)](MIXED-SIX-K3-GEOMETRY.md)
no tiene punto fijo común. Eso descarta la silla constante, pero
no prueba que el canal no conmutante 6–3–2 tenga alguna silla.
Aquí se demuestra que sí la tiene: hay un mapa suave armónico y
conforme (permitiendo ramificación) desde la cubierta tórica de la
esfera. Además, **todo mapa suave del canal** tiene grado de
hiperplano congruente con \(3,6,12,15\) módulo 18. Las cuatro clases
se realizan topológicamente. En particular, el mapa clásico debe
envolver una clase bidimensional no nula en la K3; no basta con un
recorrido que vaya y vuelva sobre una curva real.

## La clase de mapas equivariantes es no vacía

Sea \(G=\langle r,B,A\rangle=S_3\times C_3\) el grupo de orden 18,
y \(\Sigma\) la [cubierta regular](MIXED-SIX-NONABELIAN-COVER.md)
de la esfera con esas monodromías. Es un toro complejo. En cada órbita
de ramificación, de órdenes \(6,3,2\), el estabilizador es conjugado a
\(\langle r\rangle,\langle B\rangle,\langle A\rangle\), respectivamente.
Elegimos representantes con esos estabilizadores. Los mapas
considerados satisfacen \(f(gu)=g f(u)\), con identificación del grupo
de cubierta etiquetada por la terna.

Triangulamos la esfera con las tres imágenes ramificadas como
vértices. Al levantar las celdas, los estabilizadores de aristas
abiertas y caras abiertas son triviales, porque fuera de esos
vértices la cubierta no ramifica y cada celda abierta es simplemente
conexa. En cada órbita de vértices elegimos la imagen del representante
en su conjunto fijo de la K3. Todos esos conjuntos son no vacíos:
los tres relevantes tienen \(2,6,8\) puntos. Los valores elegidos
pueden ser cualesquiera. Luego extendemos por caminos en una
arista de cada órbita, por un disco en una cara de cada órbita
(la K3 es simplemente conexa), y por \(G\) a sus traslaciones.
Esto da un mapa continuo equivarante.

Para alisarlo, representamos cada recta proyectiva por su proyector
hermítico de rango uno. Las matrices monomiales de \(G\) son unitarias
y actúan linealmente por conjugación en el espacio euclídeo real de
matrices hermíticas. Aproximamos uniformemente el mapa continuo
por uno suave en ese espacio, promediamos la aproximación sobre \(G\)
para preservar equivariancia y proyectamos a la K3 por el punto más
cercano en un entorno tubular invariante. En los vértices ramificados
el resultado permanece en el conjunto fijo correspondiente y,
por cercanía y aislamiento, en el punto escogido.

## La energía alcanza un mínimo y la rotación impone conformalidad

Para minimizar no fijamos clase de homotopía ni punto fijo particular
en cada vértice. Trabajamos con todos los mapas \(G\)-equivariantes
casi en todas partes de \(W^{1,2}\), esto es, con primera derivada de
cuadrado integrable. Usamos la energía
\(\mathcal E(f)=\int_\Sigma |df|^2_{g_0}\) con la métrica de referencia
\(g_0\) de la K3. Tomamos una inclusión isométrica euclídea para este
argumento de compacidad; no hace falta que sea equivarante. Los mapas
de energía acotada están acotados en \(W^{1,2}\), ya que sus valores
quedan en un compacto. Una subsucesión converge débil en \(W^{1,2}\),
fuerte en \(L^2\) y casi en todas partes. El límite sigue en la K3
y sigue siendo equivarante (se intersectan los conjuntos de medida
plena para los finitos elementos de \(G\)). La semicontinuidad inferior
de la norma cuadrática da un mínimo. No se pierde una restricción de
homotopía al tomar el límite, porque no se impuso ninguna.

La primera variación de \(\mathcal E\) satisface
\[
  \delta\mathcal E_f(V)
    =\delta\mathcal E_f\!\left(
      \frac1{|G|}\sum_{g\in G} dg_{f(g^{-1}u)}\,V(g^{-1}u)
      \right)
\]
en un mapa equivarante: cada término de la suma da la misma
variación por invariancia isométrica de fuente y blanco. Para los
test de la ecuación débil se toman secciones acotadas de
\(W^{1,2}\) a lo largo de \(f\), por ejemplo proyecciones tangentes
de campos ambientes suaves en la fuente. La sección promedio
admite una variación equivarante mediante la exponencial de \(g_0\),
así que su variación es cero en el mínimo. Por tanto se cumple
la ecuación armónica débil **sin restringir los test**. Por el teorema
de [Hélein](https://www.numdam.org/item/SEDP_1990-1991____A10_0/)
para superficies y blancos compactos, el mapa es suave incluso
sobre los puntos de ramificación de la cubierta. Su equivariancia
vale entonces en todos los puntos. La cota positiva anterior impide
que sea constante.

En coordenada compleja \(u\) de la cubierta, la armónica tiene
diferencial de Hopf \(H=g_0(f_u,f_u)\,du^2\) (producto métrico
extendido bilinealmente). Es holomorfo porque la ecuación armónica
da \(D_{\bar u} f_u=0\). Como \(g_0\) es invariante y \(f\) equivarante,
\(H\) es invariante bajo \(G\). En el toro los diferenciales
cuadráticos holomorfos son múltiplos de \(du^2\); el generador \(r\)
multiplica éste por el cuadrado de una raíz sexta primitiva, distinto
de uno. El único múltiplo invariante es cero. Así, la silla es
débilmente conforme y, fuera de puntos de ramificación de la
aplicación, una inmersión mínima (véase [Sacks–Uhlenbeck, §1](https://annals.math.princeton.edu/1981/113-1/p01)).
En particular satisface también
la condición clásica \(T_{uu}=0\) del sector cinético interno.
No se ha demostrado que sea holomorfa en la estructura compleja de
Mukai, ni que preserve una supercarga de la hoja de mundo.

## La aritmética de los tres giros fija el grado módulo 18

Sea \(h=c_1(\mathcal O_X(1))\) la clase de hiperplano, y
\(n_h=\langle f^*h,[\Sigma]\rangle\) el grado orientado entero, definido
incluso sin holomorfía. Las matrices de \(G\) actúan en el fibrado
tautológico y, con el carácter inverso, en su dual
\(\mathcal O_X(1)\). Así \(f^*\mathcal O_X(1)\) tiene acción lineal
en la fibra sobre cada punto fijo.

En un disco ramificado de orden \(m\), usamos como generador el
que actúa sobre la coordenada local por \(e^{2\pi i/m}\); si hace
falta, es una potencia invertible del generador etiquetado.
Si su fase sobre la fibra central es \(e^{2\pi i k/m}\), llamamos
a \(k\) su peso módulo \(m\). El transporte radial con una conexión
unitaria promediada da una trivialización equivarante sobre el disco.
En el complemento de los discos la acción de cubierta es libre,
y el fibrado cociente tiene una sección no nula porque una superficie
con borde tiene \(H^2=0\). Al levantar esa sección y expresarla en
el marco del disco, su función de empalme \(a(\theta)\ne0\) satisface
\(a(\theta+2\pi/m)=e^{2\pi i k/m}\,a(\theta)\). Su giro entero
al rodear la frontera es \(k\) módulo \(m\). Sumando los giros
con las fronteras orientadas como bordes de los discos, se obtiene
\(n_h\). Hay \(|G|/m\) discos sobre cada punto ramificado, todos
con el mismo peso. Entonces
\[
  n_h\equiv 3 k_6+6 k_3+9 k_2\pmod{18}.
\]
En la K3 explícita, los dos puntos proyectivos fijos de \(r\) sobre la superficie
tienen autovalor \(-1\), así que \(k_6=3\). En \(B\) los puntos fijos
tienen fases primitivas de orden 3: \(k_3=1,2\). En \(A\)
hay puntos de los dos signos: \(k_2=0,1\). Invertir una fase
de orden 3, sea por dualizar o por cambiar el generador local,
sólo permuta las dos opciones. De ahí las cuatro clases
\(3,6,12,15\bmod18\). Cambiar la acción lineal global por un carácter
tampoco cambia el grado, que es topológico.

Cada elección de puntos fijos se extiende por el argumento celular,
así que cada residuo aparece. Más aún, cada entero de esos cuatro
residuos aparece para un **mapa suave**, no necesariamente armónico.
En efecto, \(h^2=2\cdot3=6\) por el grado de la intersección completa,
así que \(h\) es primitivo (ningún cuadrado entero mayor que uno
divide 6). Por dualidad de Poincaré en la K3, existe una clase
integral de dos ciclos de grado 1; como la K3 es simplemente conexa,
Hurewicz permite representarla por una esfera. En un disco con
órbita libre podemos modificar el mapa, dejándolo igual fuera del
disco, para insertar esa esfera con cualquier multiplicidad entera.
Repetir la modificación por \(G\) en los otros 17 discos conserva
la equivariancia y cambia el grado en un múltiplo arbitrario de 18.
La razón es que las acciones son orientadas en la fuente y preservan
\(h\) en el blanco. El alisado equivarante no cambia ese grado.

En la normalización \([\omega_0]=h\) para la forma de Kähler de
\(g_0\), la desigualdad puntual
\(2|\omega_0(df(e_1),df(e_2))|\le |df(e_1)|^2+|df(e_2)|^2\),
con \(e_1,e_2\) una base ortonormal de la fuente, da
\(\mathcal E(f)\ge 2|n_h|\ge 6\). Para \(g_R=R^2g_0\), la acción
cinética en la base es \(R^2\mathcal E/(4\pi\alpha'18)\), de modo
que
\[
 S_{\rm kin}\ \ge\ R^2/(12\pi\alpha').
\]
Esta cota no es una igualdad demostrada: ni sabemos el grado del
minimizante ni si éste satura la desigualdad.

## Qué conecta con la física y qué falta

El resultado concierne a la parte clásica bosónica del canal
geométrico **etiquetado**. Existe un punto estacionario no constante
de acción positiva, con tensión interna conforme. No da el
determinante de fluctuaciones, modos cero de fermiones, fases de
fondo, condiciones de gauge ni proyección de operadores.
Tampoco prueba que exista un Yukawa físico en 6D o que consista
en un veto general a las seis dimensiones. Dos pasos que separan
lo clásico de lo físico son decidir si hay sillas holomorfas y
contar sus modos cero con campos izquierdos y derechos específicos.

Chequeo aritmético:
[pruebas exactas de la K3](../../tests/test_mixed_six_k3_geometry.py).
