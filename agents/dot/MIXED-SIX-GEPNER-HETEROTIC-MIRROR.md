# Orden 6: los dos espines del espejo y la proyección heterótica

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** identidad analítica de bloques de toro refinados, con
comprobaciones exactas de los coeficientes de la red. Con la GSO de
Gepner y la inserción estándar, se obtiene el mismo espectro
perturbativo graduado en el punto de Fermat, conjugando el lado
derecho y reflejando una dirección transversal no compacta. No es
una identidad de amplitudes de tres puntos.

En el [espejo de red](MIXED-SIX-GEPNER-SPIN-MIRROR.md) se usó un
solo espín común. Eso no basta para una cuerda heterótica: hay que
poder elegir por separado las periodicidades internas izquierda
y derecha, y combinar con las representaciones exteriores antes
de proyectar. Hacemos la comparación antes de sumar signos; no
inferimos espectros de una función de vacío supersimétrica nula.

## 1. Caracteres de espín separados

En un factor mínimo (carga central uno), con el emparejamiento
\(b((x,y),(x',y'))=(xx'-yy')/3\), las paridades izquierda y derecha
en NS son \((-1)^x\) y \((-1)^y\). Las supercorrientes de cada lado
tienen momento \(\pm3\) y son impares; el producto de paridades
es la norma impar del operador local. Los caracteres son
\(\exp(\pi i b(p,w_i))\), con \(w_L=(3,0)\), \(w_R=(0,3)\).
El desplazamiento por \(w_i/2\) es el módulo retorcido por dicha
paridad: por ejemplo el flujo de media unidad suma \(1/2\) a
\(x\). No se identifican ambos desplazamientos como operadores
de flujo en un factor aislado. En la red total, la diferencia
para el flujo global es \((\mathbf1,0)\in\Lambda_H\), pues
\(J=\mathbf1\) pertenece tanto a \(H\) como a \(H^\perp\).

Sean \(s_i,t_i=0,1\) la periodicidad espacial y temporal de
cada lado (\(0=\mathrm{NS}\), \(1=\mathrm{R}\)). Escribimos
\[
 x=u+\tfrac32s_L,\qquad y=v+\tfrac32s_R.
\]
El rótulo entero de inserción temporal es
\((-1)^{t_L u+t_R v}\). Para aplicar una fase cúbica de residuo
\(a\), elegimos su representante **par** módulo seis y usamos
el desplazamiento \(v_a=(-a,a)\). Así, incluso con un solo
lado periódico, \(\exp[-2\pi i b_0(x+y)/3]\) tiene orden tres
para todo representante par \(b_0\) de la fase temporal.
La elección evita que el operador de orden tres adquiera
artificialmente orden seis. Los productos de \(v_a\) y
\(v_{b_0}\) son cero y sus productos con \(w_L/2\) y \(w_R/2\)
son enteros. Por tanto, ni el carácter de fase ni la paridad
temporal cambian al pasar a los enteros trasladados. Esto
fija el levantamiento sin torsión y coincide con el anterior
si ambos espines son iguales: allí el cambio de origen
Ramond adicional \((1,1)\) tiene paridad total par.

Para nueve copias el cociente por \(H\) retiene
\[
 (\mathbf u,\mathbf v)\in\Lambda_H,\qquad
 \mathbf u-\mathbf v\bmod3\in H,\qquad
 \mathbf u+\mathbf v\bmod3\in H^\perp .
\]
En ausencia de torsión espacial por \(A\), reflejar
\(\mathbf y\mapsto-\mathbf y\) da el coset dual de los mismos
espines, mediante
\(\mathbf v\mapsto-\mathbf v-3s_R\mathbf1\); la traslación
es múltiplo de tres. El momento derecho entero cambia
de paridad exactamente cuando \(s_R=1\). El signo total de
traza es \((-1)^{s_Rt_R}\), porque hay nueve factores.
Con una inserción temporal de \(A\), cada uno de los
cuatro pares intercambiados da el signo de permutación
graduada \((-1)^{u+v}\) y el factor adicional
\((-1)^{4s_R}=1\). Los osciladores de la corriente son
pares y conservan sus pesos bajo la reflexión. Así,
para todos los espines separados y ambas inserciones
temporales de \(A\), se conservan los pesos y las cargas
izquierdas, y se invierten las cargas derechas.

## 2. Bloques con torsión espacial

Bajo \(S\) se intercambian \(s_i,t_i\); bajo \(T\),
\(t_i\mapsto t_i+s_i+1\), con aritmética módulo dos.
La transformación de las dos holonomías de \(A\) es
la usual para holonomías de orden dos. Los bloques no
triviales se obtienen todos del puramente temporal,
pero para usar esto hay que comparar también las
fases modulares de ambos cocientes.

Antes de sumar sobre fases, un par de holonomías
conmutantes \((a,A^e),(b_0,A^f)\) se evalúa por las
componentes del recubrimiento de la permutación:
una copia fija, y, para cada par, dos copias
desconectadas o un toro de grado dos. Sobre cada toro,
los desplazamientos de fase a lo largo de los ciclos
son las sumas correspondientes de los representantes
pares. La estructura de espín se lleva al recubrimiento contando
el signo antiperiódico: por ejemplo un ciclo que se
recorre dos veces es periódico, y el ciclo diagonal
tiene bit \(s_i+t_i+1\). Es la construcción usual de
trazas de permutación, aplicada con los signos de
espín, no con bits de espín tratados como holonomías
bosónicas.

Para un toro semilla, la transformación \(S\) de la
theta trasladada por \(\delta=v_a+(s_Lw_L+s_Rw_R)/2\)
y con inserción \(\epsilon=v_{b_0}+(t_Lw_L+t_Rw_R)/2\)
se obtiene por Poisson; la fase de intercambio depende
de \(b(\delta,\epsilon)\bmod1\). En \(T\), el multiplicador
constante depende de \(b(\delta,\delta)/2\bmod1\),
y el término lineal reproduce \(t_i+s_i+1\) por la
paridad de la red. Los productos enteros y nulos de
arriba dejan exclusivamente los términos de espín en
ambos multiplicadores. Esto vale en todas las
componentes, pues la forma y el grado del recubrimiento
son comunes. Por tanto los multiplicadores, incluidos
los de Jacobi para las cargas, no dependen de si las
fases se suman en \(H\) o en \(H^\perp\). El factor de
Jacobi es cuadrático en las fuentes y tampoco cambia
al invertir la fuente derecha. Como \(s_Rt_R\bmod2\)
es modularmente invariante, el signo comparativo
\((-1)^{s_Rt_R}\) se extiende a las cuatro holonomías de
\(A\). En términos de Arf, cuando el recubrimiento
tiene grado dos los cuatro pares aportan cuatro
signos iguales, y sólo queda el de la copia fija.
Véanse [Borisov–Halpern–Schweigert](https://arxiv.org/abs/hep-th/9701061)
para los bloques de permutación y
[Karch–Tong–Turner](https://arxiv.org/abs/1902.05550) para
la dependencia de la paridad de Ramond respecto a Arf.

## 3. Qué sobrevive a la GSO

En cuatro dimensiones, el fermión transversal exterior
derecho es un fermión complejo de carga
\(k+s_R/2\), \(k\in\mathbb Z\), con inserción
\((-1)^{t_R k}\). Conjugarlo manda \(k\) a \(-k-s_R\),
por lo que aporta el mismo signo \((-1)^{s_Rt_R}\)
que el sistema interno. Al reflejar también la
coordenada bosónica correspondiente se preserva el
producto que entra en la supercorriente exterior.
La multiplicación de ambos signos da uno **en
cada bloque**, antes de la suma GSO. La carga total
derecha cambia de signo: conservar carga total
impar es el mismo proyector, y el flujo de media
unidad se intercambia con su inverso. En la izquierda
no cambia ninguna etiqueta de carga o espín; por
tanto se puede aplicar el mismo mapa bosónico
\(SO(2)_1\to SO(10)_1\times E_8\) y las mismas
selecciones de corriente simple del Gepner de
inserción estándar. Para el mapa y las proyecciones,
véase [Fuchs, Schweigert y Walcher, hep-th/0003298](https://arxiv.org/abs/hep-th/0003298).
Se trata de espectros comparados con las helicidades
cuatridimensionales reflejadas, no de deducir una
paridad física como simetría de un espectro quiral.

Esto explica por qué la diferencia observable en
la teoría de espín interna no es, por sí sola, una
diferencia entre los dos espectros de cuerda.
Sigue sin probarse el transporte de la interacción
\(1/6,1/3,1/2\): los productos entre módulos torcidos
por \(A\) no se han comparado, y el paso por la
deformación de Hesse no protege automáticamente el
Yukawa de tres osciladores. Tampoco una igualdad
de espectros en Fermat prueba que toda la rama se
describa geométricamente, ni que sea intrínsecamente 4D.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_split_spin.
