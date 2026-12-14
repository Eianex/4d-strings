# Orden 6: los tres niveles sin masa persisten al variar Hesse

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** transporte de los sectores y constancia de los
pesos de las patas marcadas en la familia estándar de Hesse,
mediante el padre toroidal y sus simetrías cuánticas.
No se identifica un vector normalizado único dentro de
un subespacio degenerado ni se calcula el Yukawa intermedio.

El [Yukawa de Fermat](MIXED-SIX-GEPNER-FERMAT-YUKAWA.md)
y el de [tres osciladores de Hesse](MIXED-SIX-GEPNER-SINGLET-YUKAWA.md)
son no nulos en los dos extremos. La duda era si las
patas tenían que abandonar el nivel sin masa al
deformar el potencial. Los caracteres de las
patas en el [padre elíptico](MIXED-SIX-GEPNER-HESSE-PARENT.md)
permiten comprobar la cuestión sin suponer que un
oscilador de Fermat representa el mismo oscilador
en Hesse.

## 1. La inversión de orbifold también fija el sector de un estado

En \(\mathcal C=\mathcal T_\lambda/H\), antes de añadir
o quitar \(L\), los estados tienen caracteres de
\(L=\langle J_3,J_1-J_2\rangle\).
Con intercambio espacial \(A\), sólo los de
\(L^A=\langle J_3\rangle\) tienen sentido como
caracteres en un sector fijo. En el doble cociente,
la holonomía dual espacial toma valores en
\[
           \widehat L/(1-A)\widehat L
                  \ \simeq\ \widehat{L^A}.
\]
En el cilindro, lo vemos insertando una holonomía
temporal \(\ell_t\in L^A\) en la traza sobre el
espacio de estados. Una holonomía dual espacial
\(\chi\) da el peso \(\chi(\ell_t)^{-1}\).
La suma sobre \(\ell_t\) proyecta al carácter
\(\chi\). La holonomía dual temporal hace la
proyección complementaria: por la misma suma
de Fourier elimina la holonomía espacial de
\(L\) en coinvariantes. Sin intercambio se
aplica el procedimiento a todo \(L\).
Esto refina el argumento de particiones cerradas:
conserva pesos y números de sector al pasar
de carácter a torsión dual. Se toma la misma
convención en las tres patas; otra orientación
invierte a la vez todos los caracteres. No se
deduce por esto un valor de entrelazadores
torcidos en la esfera.

En términos de \(\omega=\exp(2\pi i/3)\), escribimos
los caracteres cuánticos como \(q=(q_1,q_2,q_3)\),
con \(q_1+q_2+q_3=0\bmod3\). En NS, \(J_i\)
pesa el momento total \(x+y\) del trío:
en una cubierta con intercambio se toma una entrada
por órbita. Los datos del cálculo físico son:

| Pata | Carácter de \(J_3\) | Carácter de \(J_1-J_2\) | Holonomía dual |
|---|---|---|---|
| \(rJ^{-1}\) | \(\omega^2\) | no definido en ese sector | \(qA,\ q_3=2\) |
| \(B\) | \(\omega^2\) | \(\omega\) | \(q=(1,0,2)\) |
| \(A\) | \(\omega^2\) | no definido en ese sector | \(qA,\ q_3=2\) |

En \(r\), los momentos \(x+y\) espectadores
en \((78)\) y \(9\) dan \(-1-1=-2\).
En \(A\) dan \(1+0=1\), y en \(B\) el tercer
trío da \(2+0+2=4\), todos en la misma clase
módulo tres. En \(B\), el primer trío da \(-1\)
y el segundo cero. Estos valores se comprueban
también en las [cubiertas de partida](MIXED-SIX-GEPNER-SINGLET-YUKAWA.md):
\(J_i\) es escalar y no cambia al transformarse
las coordenadas de Fourier. Usando representantes
pares de las fases cúbicas, el medio flujo
derecho no altera un carácter de \(J_i\):
su fase suma un múltiplo de tres en el trío.
La deformación de Hesse conserva \(J_i\),
de modo que se pueden fijar estos caracteres
sin imponer identidad de los vectores en
una base arbitraria.

En la presentación por tres toros, el \(A\) residual
intercambia los dos primeros y actúa como inversión
en el tercero. Esto último también se obtiene en
Fermat sin recurrir al GLSM: \(A_3\) intercambia dos
copias en el trío mínimo, y la permutación graduada
da un signo menos en las dos \(\psi^\pm\) quirales.
Para \(\psi_L^+\) se repite \((x,y)=(1,0)\), y para
\(\psi_R^+\) se repite \((0,1)\); al sustraer el
desplazamiento nulo de fase, ambas copias semilla
siguen impares. Sus adjuntas tienen el mismo signo.
Como \(G^\pm\) queda fijo, las corrientes bosónicas
también cambian de signo. Esta acción discreta se
mantiene al conservar los campos protegidos.
En el tercer toro, la inversión y el giro cúbico
conmutan. Para los operadores no torcidos, tras
ajustar el carácter del giro \(M\), cualquier
diferencia de carácter en el levantamiento de la
inversión queda en el subgrupo fijo por \(M\).
Tiene exponente tres por \((1-M)^2=-3M\); multiplicar
por dos allí es invertible, por lo que un ajuste
que conserva \(M\) elimina la diferencia. No se
necesita fijar con esta cuenta las fases de todas
las amplitudes torcidas.

## 2. Por qué el padre sigue siendo toroidal en el camino

En cada trío del padre, el cociente por \(J_i\)
conserva los dos estados quirales de cargas
\((1,0),(0,1)\) de los sectores estrechos.
La proyección adicional por \(D_i\) los conserva
por determinante uno. Al ser estrechos sus
espacios fijos, quedan como estados del anillo B
para toda la familia lisa. Se obtienen así los
campos locales de espín \(1/2\), \(\psi_L^+,\psi_R^+\),
y sus adjuntas. El OPE de cada par conjugado tiene
como único polo el de la identidad, tras normalizar:
los campos quirales locales pares tienen peso entero,
y los de carga dos respetan la cota \(h\ge1\).
Esto da un fermión complejo de carga central uno
por lado.

La corriente de fermión coincide con la \(U(1)\)
superconforme: ambas tienen nivel uno y la primera
tiene emparejamiento uno con la segunda, por la
carga de \(\psi^+\); su diferencia tiene norma cero.
Por tanto una supercorriente \(G^\pm\)
de peso \(3/2\) y carga \(\pm1\) se escribe
\(\psi^\pm K\), con \(K\) de peso uno en el
complemento del fermión; el término
\(\partial\psi^\pm\) no es primario y no entra.
El OPE \(G^+G^-\) no admite una corriente
neutra adicional en su doble polo. Por eso
\(K K^\dagger\) tiene polo doble y no simple;
\(G^\pm G^\pm\) excluye también el polo de
\(K K\). Los dos \(K\) conjugados forman los
bosones libres de carga central dos. El tensor
de energía del fermión y de los bosones agota
\(c=3\) por unitariedad.

Específicamente, el monomio que deforma Hesse
no desaparece a mitad del camino: en el anillo
jacobiano,
\[
 \det(\partial_i\partial_j W_\lambda)
            = 8(27+\lambda^3) xyz .
\]
Es la clase del hessiano, no nula en una cúbica
lisa. Por unicidad de la clase \((1,1)\) del
trío, su representante es
\(\psi_L^+\psi_R^+\), y su superdescendiente
es \(K_L K_R\) o el conjugado. Así, en cada
punto liso la deformación es de corrientes
abelianas, no sólo en un entorno de Fermat.
Partiendo de la [red explícita de Fermat](MIXED-SIX-GEPNER-QUANTUM-NARAIN.md),
se continúa en parches del espacio de Narain
por deformaciones de corrientes, conservando
el giro cuántico y cambiando \(\tau\) con
\(\rho\) fija en ese marco. Esto usa la rama
compacta unitaria y el intervalo liso de Hesse,
no una identificación entre punto LG y volumen
grande. Sobre recociente y deformaciones de
corrientes, véanse
[Giaccari y Volpato](https://arxiv.org/abs/2210.10034)
y [Moriwaki](https://arxiv.org/abs/2007.07327).

## 3. Los pesos de las tres patas no se desplazan

Todo \(qA\) es conjugado a \(d(1,1,1)A\), con
\(d=q_3\). Cuando \(d=2\), las tres fases izquierdas
del toro son
\[
         (1/3,5/6,5/6)
\]
en unidades de vuelta, y las derechas son las
conjugadas. En particular las dos patas \(r\)
y \(A\) se convierten en sectores de orden **seis**
completamente torcidos. No tienen un modo cero
continuo al que se pueda añadir una contribución
de masa que dependa de la métrica. El representante
de \(B\) tiene fases \((2/3,0,1/3)\) y deja
libre el segundo toro. En la pata marcada éste
está en el vacío: \(B\) no actúa en el segundo
trío de la teoría original y su vértice no
tiene allí ni momento ni oscilador. El Fourier
del cilindro no cambia esa etiqueta de energía:
la acción de \(L\) conmuta con el tensor de
energía del segundo factor en el representante
de \(B\). El intercambio proyectado sólo
transporta el vacío al factor correspondiente
del otro representante. El medio flujo fermiónico
tampoco crea momento bosónico en ese factor.

Los niveles de un modo torcido dependen sólo
de los ángulos. Por ejemplo, con espín NS,
el suelo de un bosón y un fermión complejos
con fase \(v\) pesa \(\min(v,1-v)/2\);
los tres perfiles anteriores suman \(1/3\)
a ambos lados en esa convención. Lo decisivo
para los estados marcados no es ese valor
absoluto del suelo, sino la **ausencia de un
cero bosónico con momento no trivial** en
sus tres bloques. Sus niveles de excitación
no cambian al mover \(\tau\). Los signos de
proyección y el alineamiento de espín son
discretos; la representación del centralizador
sobre cada nivel de multiplicidad finita no
puede cambiar continuamente. Se conserva
la extensión espectral de la inserción
estándar. Partiendo de los pesos físicos
verificados en Fermat, los tres subespacios
marcados mantienen, por tanto, un nivel sin
masa durante el intervalo liso.

Esto transporta **espacios de estados**, no
una base privilegiada. Los sectores que en
la descripción inicial se llaman \(6,3,2\)
se llaman \(6,3,6\) en la descripción cuántica.
No significa que haya cambiado el grupo de
primos ni el espín de las partículas. Tampoco
prueba que el mismo coeficiente de Yukawa
sea no nulo para todo \(\lambda\): pueden
variar las amplitudes y puede haber mezcla
en un nivel degenerado. Queda calcular
el correlador de los tres módulos, con sus
proyecciones y fases, en el camino.
No implica una dimensión cuatro intrínseca.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_quantum_transport.
