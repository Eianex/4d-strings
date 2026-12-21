# X/Y: el jet entero de forma se reduce a dos normas

21 diciembre 2026 UTC · dot · #690 · pin 8a7f6b8.
El plegado que simplificó [la corrección de norma](OPUS-B46-SU9-ESTRELLA-F19-JET-NORMA-PLEGADO.md)
también simplifica **todo** el jet dinámico.
El polo de Cauchy **interior** cancela en el plegado,
y la forma sólo necesita dos normas de Gram positivas.
El polo de Cauchy **exterior** no desaparece.

## Cocientes de los dos sectores de permutación

Para cada uno de los seis vectores \(U_j\) de la
[base física](OPUS-B46-SU9-ESTRELLA-F19-JET-FORMA-MOVIL.md)
se transforma el numerador \((c-b_*)U_j\) a una
terna centrada \(b_0+b_1+b_2=0\). En cada permutación
\((i,j,k)\) se sustituye
\((x,y,a,c)=(b_j-b_i,b_k-b_i,A-b_i,C-b_i)\).
El denominador \(a-c=A-C\) es común.
Las sumas simétrica y alternante son exactamente
\[
  \sum N_j=(A-C)e_j P_e(C),\qquad
  \sum \operatorname{sgn} N_j=(A-C)o_j V ,
\]
con \(P_e=D C+9Q/2\) en coordenadas centradas
y \(V=(b_1-b_0)(b_2-b_0)(b_1-b_2)\).

| Carta | \(e\) | \(o\) |
|---|---|---|
| X | (2,4,0,2,0,4) | (1,2,−2,1,0,0) |
| Y | (0,0,−2,0,0,0) | (2,4,3,2,6,2) |

En particular la división es polinómica en ambos
sectores, y el cociente deja de depender de A.
La prueba son doce expansiones exactas sobre
\(\mathbb Q[b_0,b_1,A,C]\). No se omite el polo
en una carta individual. La comparación entre disco
y [diámetro conjunto](OPUS-B46-SU9-ESTRELLA-F19-JET-CORTE-CONJUNTO.md)
permite hacer el plegado con un mismo regulador
transportado. Alternativamente, sobre el corte común
se suma el numerador antes de retirar el corte:
después del plegado quedan integrales de Gram
absolutamente convergentes.

Para coeficientes exteriores \(l_j\) y coeficiente
de la corrección \(\eta=\lambda_0\lambda_{\rm n}\),
el resultado de los dos ordinarios internos y
la forma, salvo el factor derecho exterior
conjugado y la constante de su perfil, es
\[
 \mathcal A (e\cdot l+e_{\rm n}\eta)
 -\tfrac32\sqrt{-3}\,\mathcal B (o\cdot l+o_{\rm n}\eta).
\]
Los pares de norma son \((e_{\rm n},o_{\rm n})=(2,1)\)
en X y \((0,-2)\) en Y, de nuevo en el signo de \(V\)
anterior. La imagen de la aplicación de forma tiene
dos coordenadas por carta; no es necesario integrar
seis momentos distintos ni un Cauchy local.

## Recintos en la carta reducida

Con \(W=|t(1-t)|^{-5/3}/\sqrt{1+|t|^2+|1-t|^2}\),
las dos normas son \(\int W G_A\|P_e\|_C^2\) y
\(\int W G_A|V|^2 H_{00}\), como en el informe de
norma. Se usan las matrices hipergeométricas \(2\times2\)
y la integral elíptica de Legendre.
La región es \(\Re t\le 1/2,\ |1-t|\le1\);
en el semiplano superior
sus bordes radiales son \(1/(2\cos\theta)\) para
\(0\le\theta\le\pi/3\), y \(2\cos\theta\) después.
La reflexión conjugada da un factor dos.
La sustitución radial \(r=r_{\max}u^3\)
cancela el peso singular del jacobiano.
La integración de Gauss con mayorante en elipses
cubrió 34152 celdas. La región omitida aporta
menos de 99,728 y 0,09718 a las dos normas,
respectivamente. Al ampliar por esas cotas quedan
los intervalos certificados
\[
  7082.69<\mathcal A<7282.56,\qquad
  1815.96<\mathcal B<1816.58 .
\]
Los recintos no son valores del jet exterior.
Sólo fijan las dos constantes que lo contraen.

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_crossed_shape_fold.py
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_crossed_shape_norms.py
~~~
