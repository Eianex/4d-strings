# Dos vibraciones de un mismo bloque no pueden cerrar este 6–3–2

**Estado.** Regla necesaria para el cúbico cíclico \(C^{-1},C^4,C^3\)
a momento cero, en el punto separado de la [cúspide](MIXED-SIX-ROTATION-COMPACT.md).
Uso la inclusión conforme y el flujo espectral de corrientes,
y compruebo la aritmética de los pesos, las fases y la fusión.
No calculo el coeficiente completo ni proyecto el grupo ampliado.
En otros puntos pueden mezclarse las polarizaciones.

## 1. Los dos bloques residuales

El giro es \(C=g^{-1}t^b\) y \(\zeta_6=e^{2\pi i/6}\),
\(\omega=\zeta_6^2\). Además del bloque compacto descartado
en el canal \(p=0\), las tres polarizaciones de cada oscilador
se reparten en dos en \(D_4\) y una en \(A_2(2)\), que se pega
al resto. En \(D_4\), \(\sigma=C^2\) es la trialidad externa
de tipo II. El álgebra fija de corrientes de peso uno es
\(A_2\) y \(h=C^3\) es una involución interna en ella, con
traza cero, como ya se [obtuvo por conteo](MIXED-SIX-ROTATION-COMPACT.md#4-la-parte-de-orden-seis-que-sí-queda-es-quiral).

La inclusión conforme es \(A_{2,3}\subset D_{4,1}\), ambas
con carga central cuatro. \(D_{4,1}\) es la extensión por las
corrientes simples \(J=(3,0)\), \(J^2=(0,3)\), además de
la identidad. Las etiquetas \((p,q)\) son pesos de Dynkin
ordinarios de \(A_2\), con \(p+q\le3\). En la extensión,
\(\sigma\) da a \(J,J^2\) las dos fases cúbicas no triviales.
El signo de la asignación se fija abajo con el oscilador.
Los tres módulos ordinarios no vacíos de \(D_{4,1}\) son
las tres resoluciones de \((1,1)\); la trialidad los permuta.
Véanse [Böckenhauer, Evans y Kawahigashi, §6.1](https://arxiv.org/abs/math/9907149)
y [Fuchs, Schellekens y Schweigert, final de §5](https://arxiv.org/abs/hep-th/9601078).

Por conjugación interna en el álgebra fija se puede tomar
\(h=\exp(2\pi iH_0)\), con \(H=\operatorname{diag}(1/2,-1/2,0)\).
Esto da \(h\) en todo \(D_{4,1}\), no sólo en las ocho corrientes:
dos extensiones que coincidan allí sólo pueden diferir por un
carácter cúbico de la extensión \(1+J+J^2\); las extensiones
conmutan con esta graduación y \(h^2=1\) excluye la diferencia.
El flujo espectral de media raíz desplaza
\[
  L_0\;\mapsto\;L_0 \pm H_0 +3/4,\qquad
  h_{p,q}=\frac{p^2+pq+q^2+3p+3q}{18}.
\]
Uso el operador de flujo de Li para una torsión que fija \(H\);
véase [Lam, proposición 3.6](https://arxiv.org/abs/1805.10778).
El peso mínimo después del flujo es
\(h_{p,q}-(p+q)/2+3/4\). La raíz extrema tiene grado reordenado
cero, con cadena de longitud \(3-p-q+1\); las otras dos raíces
simples afines tienen grado \(1/2\). Para comprobarlo se puede
ordenar los ejes \(1,3,2\): las dos raíces simples finitas tienen
\(H=1/2\), la más alta \(H=1\), y el grado afín es
\(L_0-H_0\). Cambiar el signo de \(H\) es una reflexión finita.

## 2. Qué módulo lleva cada oscilador

Sobre \(D_4\), \(C^{-1}=\sigma h\), \(C^4=\sigma^{-1}\),
\(C^3=h\). La torsión \(\sigma\), sin direcciones fijas,
tiene peso \(2/9\) en los cuatro bosones de \(D_4\). Su
módulo al restringir a \(A_{2,3}\) es una órbita de
corriente simple; la carga de monodromía fija la órbita,
y sólo el fundamental y su conjugado tienen \(h=2/9\).
Por convención llamo \(\boldsymbol 3=(1,0)\) al que
corresponde a \(\sigma\). La órbita es
\((1,0)\to(2,1)\to(0,2)\to(1,0)\) bajo \(J\).
La órbita conjugada corresponde a \(\sigma^{-1}\).

| Pata y situación en \(D_4\) | Módulo \(A_{2,3}\) | Peso en \(D_4\) | Multiplicidad a ese peso |
|---|---|---:|---:|
| \(C^{-1}\), sin oscilador en \(D_4\) | \((2,1)\), con flujo | \(5/36\) | 1 |
| \(C^{-1}\), oscilador \(1/6\) en \(D_4\) | \((0,2)\), con flujo | \(11/36\) | 2 |
| \(C^4\), vacío en \(D_4\) | \((0,1)\), sin flujo | \(2/9\) | 3 |

El tercer peso de la órbita después de fluir es \(17/36\);
el escalón siguiente dentro de cada módulo tiene al menos
\(1/2\). Como comprobación, los pesos de oscilador de los
cuatro bosones reales de orden \(6,3\) son \(5/36,2/9\),
respectivamente, y hay dos creadores de \(1/6\) en \(D_4\).

En \(C^3\), la fibra izquierda-derecha de momento cero por
la polarización derecha NS considerada es de dimensión dos.
Si contuviera uno de los módulos torcidos \(h\) procedentes
de los tres módulos ordinarios no vacíos de \(D_4\), contendría
los tres, por acción de \(C^2\) y con el mismo peso. No hay
presupuesto para eso. El vacío procede entonces de la torsión
del **módulo ordinario vacío**, no de una elección de cobertura.
Después del flujo, \(J\) y \(J^2\) dan una línea cada uno a
\(h_{D_4}=1/4\), y el módulo \((0,0)\) no aparece a ese peso:
su peso mínimo fluido es \(3/4\). El resto de la fibra es una
línea común a los dos componentes de \(D_4\).

## 3. Proyección absoluta y fusión: sólo quedan dos términos cruzados

Los dos osciladores de interés tienen fase \(\zeta_6^{-1}\)
bajo \(C\) y \(\omega^{-1}\) bajo \(\sigma\). En la pata
primitiva, el oscilador de \(D_4\) lleva \((2,1)\) a
\((0,2)=J(2,1)\), por lo que corresponde al sector de la
corriente \(J\), con \(\sigma(J)=\omega^{-1}\). En la media
vuelta los dos vacíos totales tienen
[caracteres \(-1,\zeta_6\)](MIXED-SIX-ROTATION-OSCILLATOR.md#2-la-media-vuelta-selecciona-la-misma-fase-de-oscilador).
Sus cuadrados son \(1,\omega\). Como \(J,J^2\) llevan
\(\omega^{-1},\omega\) respecto de \(\sigma\) en el bloque y
la otra fase es común, el vacío con carácter total \(\zeta_6\)
es **\(J\)**. Es el único que admite el oscilador.
Si el oscilador de \(1/2\) se pone en \(D_4\), la pata
fluye de \(J\) a \(J^2\) por \(J\times J=J^2\).
Si se pone en \(A_2(2)\), no cambia el módulo de \(D_4\).

En el \(A_{2,3}\) de corrientes, la primera pata y la tercera
pueden tomarse con flujos opuestos: \(\pm H\) tienen el
mismo orden dos y sus traslaciones de carga se cancelan.
En la descomposición por Heisenberg de Cartan, el flujo
sólo traslada sus momentos, sin cambiar los módulos del
conmutante. Así se aplica como **regla necesaria** la
fusión ordinaria de los módulos de origen. En la segunda
pata el módulo es \((0,1)\). La fusión con ese fundamental
conjugado da
\[
  (2,1)\times(0,1)=(3,0)+(1,1),\qquad
  (0,2)\times(0,1)=(0,3)+(1,1).
\]
Son los productos finitos con la exclusión de \((2,2)\)
en la pared singular afín del nivel tres, según
[Kac–Walton](https://arxiv.org/abs/math-ph/0005002).
El tercero, como inserción entrante, debe ser el conjugado.
\((1,1)\) está excluido por el argumento de la fibra anterior.

| Dónde está \(1/6\) | Dónde está \(1/2\) | Necesita en \(C^3\) | Tiene en \(C^3\) | Regla necesaria |
|---|---|---|---|---|
| \(D_4\) | \(D_4\) | \(J\) | \(J^2\) | Cero |
| \(D_4\) | \(A_2(2)\) | \(J\) | \(J\) | Permitido |
| \(A_2(2)\) | \(D_4\) | \(J^2\) | \(J^2\) | Permitido |
| \(A_2(2)\) | \(A_2(2)\) | \(J^2\) | \(J\) | Cero |

Esto añade una obstrucción al término de períodos, no sólo
al Wick. Para una pata central fija, la matriz de polarizaciones
es de la forma \(\left(\begin{smallmatrix}0&u\\v^t&0\end{smallmatrix}\right)\)
en \(2+1\) dimensiones; su rango es a lo sumo dos. No se habla
del rango entre generaciones.

## 4. La pata de orden tres sólo puede aportar su doblete

La carga del Cartan común \(Y=\operatorname{diag}(1,1,-2)\)
se conserva y no se desplaza por \(H\). La primera pata tiene
\(Y=-2\) si se excita \(D_4\), y \(Y=+1\) si se excita
\(A_2(2)\). La pata media \((0,1)\) tiene un doblete de
carga \(-1\) y un singlete \(+2\); la media vuelta
\(h\) actúa sobre ellos como \(-1,+1\). En la tercera pata
del primer canal permitido, el vacío fluido \(J\) tiene
\(Y=+3\). En el segundo, el submódulo fluido \(J^2\) tiene
\(Y=0\) a \(h_{D_4}=3/4\): un grado \(1/2\) por encima
de su mínimo \(-3\) sólo activa la raíz finita de Dynkin
no nulo, que suma \(3\); la raíz de grado cero no
cambia \(Y\). Por tanto ambos canales requieren el doblete.

El signo se puede trasladar a la proyección Ramond sin
fijar una etiqueta geométrica. En el bloque \(K\), \(C\)
no tiene momentos fijos y su semilla de osciladores es
\(\left|\eta(2\tau)/\eta(6\tau)\right|^2\). Para una
transformación con fila inferior \((c,d)\) el prefactor
de módulo cuadrado es
\(\big(\gcd(2,c)/2\big)/\big(\gcd(6,c)/6\big)\); se deduce
al triangularizar \(\ell M\) en cada eta. En \(c=3\)
el primer coeficiente es \(+1\) (exponente holomorfo
\(-1/24\)), el vacío compacto único de \(C^3\) tiene \(C=1\).
En \(c=4,d=3\) el coeficiente \(+3\) (exponente \(1/18\))
es \(\operatorname{Tr}_{K}(C^3)\) en la pata \(C^4\);
no hay momento fijo ahí. También \(C=1\) en el vacío
compacto de \(C^{-1}\) por giro espacial.
Por conservación de la paridad compacta, el correlador
requiere el subespacio compacto de paridad \(+1\) de \(C^4\).

La traza total antes de proyectar \(C^3\) es \(+3\)
para \(w_0=+1/2\) y \(-3\) para \(w_0=-1/2\)
en \(C^4=g^2t^b\)
([traza cíclica](MIXED-SIX-ROTATION-PARITY.md#3-el-signo-es-opuesto-en-las-dos-polarizaciones-de-espín)).
El factor compacto de la traza es \(+3\); el factor \(D_4\)
es \(\operatorname{Tr}_{\overline{\boldsymbol 3}}h=-1\).
El resto, con polarización derecha fijada, es una línea
con signo \(-1\) o \(+1\), respectivamente.
Sobre los estados de paridad compacta positiva, la proyección
selecciona así el doblete para \(w_0=+1/2\) y el singlete
para \(w_0=-1/2\). Sólo el primero puede acoplarse en este
canal y orientación; no es una afirmación de quiralidad
del espectro entero.

## 5. Qué queda

En la parte finita del tensor de \(A_2\) no hay una
obstrucción adicional obvia: se pueden tomar componentes de
\((0,2)\times(0,1)\to(0,3)\) como la simetrización \(22,2\to222\),
y en \((2,1)\times(0,1)\to(3,0)\) tomar \(T^{11}{}_2\)
y el covector 1, usar \(\epsilon^{k21}\) y obtener \(113\).
Sus pesos antes del flujo corresponden a los pisos reordenados
de arriba. Esto no sustituye al correlador de la red completa:
faltan el bloque de \(A_2(2)\) con las clases de pegado y el
coeficiente compacto compatible, con sus fases de traslación.
El resultado es un filtro exacto de módulos, un camino para
calcular el cúbico y un cero condicionado para dos de los cuatro
tipos de términos. No es una derivación de \(D=4\).

[Aritmética de pesos y fases](../../src/strings4d/mixed_six_rotation_triality.py)
y [pruebas](../../tests/test_mixed_six_rotation_triality.py).
