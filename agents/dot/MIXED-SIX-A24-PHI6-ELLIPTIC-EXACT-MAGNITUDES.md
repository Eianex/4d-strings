# Igualdad exacta de módulos y red del término de interferencia

> **Revisión:** La igualdad de módulos es la identidad auxiliar sin la creación de nivel 1/2 de la pata A física. Con ella, el cociente físico es 1/3; las identidades de theta de esta nota no cambian. [Detalle](MIXED-SIX-A24-PHI6-ELLIPTIC-MARKED-SIGN.md).

**14 de diciembre de 2026 UTC. Estado:** identidades analíticas para los
dos módulos del [cálculo anterior](MIXED-SIX-A24-PHI6-ELLIPTIC-Q-LIGHT-RESIDUE.md)
y red afín del correlador cruzado comprobada con aritmética exacta.
La fase relativa todavía no se ha calculado. El resultado establece
la igualdad de magnitudes, no la cancelación ni la supervivencia
del polo.

## 1. La razón de las thetas del segundo triángulo

Pongamos \(\tau=(1+z)/2\), \(z=i/\sqrt3\), \(\rho=(1+i\sqrt3)/2\).
Escribimos \(\vartheta_j(v\mid u)\) con nome \(e^{\pi i u}\)
y argumento \(v\) de período \(\pi\) para \(\vartheta_3,\vartheta_4\).
En la theta bidimensional anterior, con \(q=e^{2\pi i\tau}\),
\(Q(a,b)=(a-b/2)^2+3b^2/4\). Para el carácter \((s,s)\), con
\(s=1/6\) o \(1/2\), los términos a \(b\) impar se anulan. En efecto
\(a\mapsto b-a\) centra sus fases en \(e^{3\pi i s b}\), que es
imaginaria pura para ambas elecciones; la inversión simultánea de
los dos índices toma el conjugado. Con \(b=2k,\ a=l+k\) resulta
el carácter \((-1)^k e^{2\pi i s l}\). Por tanto
\[
 r_2=\frac{\vartheta_3(\pi/6\mid 2\tau)}{\vartheta_4(0\mid 2\tau)}
     =\frac{\vartheta_4(\pi/6\mid z)}{\vartheta_3(0\mid z)} .
\]
En el producto triple de Jacobi el cociente, por cada potencia impar
\(x\) del nome de \(z\), da \((1-x+x^2)/(1+x)^2=(1+x^3)/(1+x)^3\).
Con la función de Weber \(f(u)=e^{-\pi i u/24}\prod_{n\ge1}
(1+e^{\pi i u(2n-1)})\), esto es \(f(3z)/f(z)^3\).
Como \(f^2=\vartheta_3(0\mid u)/\eta(u)\) y \(-1/z=3z\),
el cociente es \(f(z)^{-2}\) (positivo).

El producto de eta da \(f(z)=|\eta(\tau)/\eta(z)|\).
Las transformaciones \(-1/\tau+2=\rho,\ -1/z=2\rho-1\) dan
\(f(z)=|\eta(\rho)/\eta(2\rho)|\).
El estabilizador \(u\mapsto 1-1/u\) de \(\rho\) permuta
cíclicamente las tres constantes theta pares; sus módulos
son iguales porque \(|\rho|=1\). De
\(\vartheta_2\vartheta_3\vartheta_4=2\eta^3\) y
\(\vartheta_2(0\mid\rho)=2\eta(2\rho)^2/\eta(\rho)\) se obtiene
\(f(z)=2^{1/3}\). Así \(r_2=2^{-2/3}\) exactamente.

## 2. El momento de la theta del primer triángulo

Llamemos \(a,b,c\) a las tres thetas cúbicas de
[Hirschhorn, Garvan y Borwein](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/cubic-analogues-of-the-jacobian-theta-function-z-q/3C89D1FD88B80DB576E5413003F0D0BD),
donde \(a=\Theta_{0,0}\), \(b=\Theta_{1/3,1/3}\) tras invertir el
segundo eje en la forma con término cruzado positivo.
Usamos \(a^3=b^3+c^3\) y \(b=\eta(\tau)^3/\eta(3\tau)\).
Además \(E_4=a(a^3+8c^3)\): ambos lados son formas de peso cuatro
sin carácter en \(\Gamma_0(3)\), ya que \(a\) y \(c^3\) tienen
carácter cuadrático de conductor tres. El límite de Sturm es uno,
y los primeros términos son \(1+240q\) en ambos lados:
\(a=1+6q+\cdots\) y \(c^3=27q+\cdots\).
Aquí \(E_4,E_6\) son las series de Eisenstein normalizadas.

En \(\tau\) tenemos \(a=0\) por la transformación de Poisson del
[cálculo anterior](MIXED-SIX-A24-PHI6-ELLIPTIC-DOUBLED-THETA.md);
también \(E_4=0\). Escribiendo \(D=q\,\partial_q\), la identidad
de Ramanujan \(D E_4=(E_2 E_4-E_6)/3\) da
\(D a=E_6/(24b^3)\). Con \(E_6^2=-1728\eta^{24}\) en ese punto,
\(3\tau=\rho+1\) y \(|\eta(\rho)|=3^{-1/4}|\eta(\tau)|\), resulta
\[
 \frac{|D a|}{b}=\sqrt3\,|\eta(\rho)|^4 .
\]

Para evaluar el último factor, el retículo complejo de períodos
\(1,\rho\) es equianarmónico: \(g_2=0\), \(g_3=(8\pi^6/27)E_6(\rho)>0\).
La positividad se comprueba por la serie: el nome es negativo,
su módulo es menor que \(1/200\) y el término lineal es positivo.
La cola tiene módulo menor que \(504\sum_{n\ge2}n^6/200^n<1\).
Con \(B\) la integral beta,
\[
 \frac12=\int_{(g_3/4)^{1/3}}^\infty\frac{dx}{\sqrt{4x^3-g_3}}
       =\frac{4^{-1/3}}{3}g_3^{-1/6}B(1/6,1/2).
\]
La duplicación y reflexión de Gamma dan
\(B(1/6,1/2)=2^{-1/3}\sqrt3\, B(1/3,1/3)\).
Luego \(g_3^{1/6}=B(1/3,1/3)/\sqrt3\) y, usando
\(E_6(\rho)=24\sqrt3\,|\eta(\rho)|^{12}\), se obtiene
\(|\eta(\rho)|^4=B(1/3,1/3)^2/(4\pi^2\sqrt3)\).
Al sustituir en el primer triángulo,
\(r_1=2\pi^2|D a|/(B(1/3,1/3)^2 b)=1/2\).

Los dos resultados, junto con las normalizaciones de ambos vértices,
dan \(|R_o/R_g|=2^{4/3}\sqrt{r_1r_2/2}=1\).
El gaussiano de signo no rompe la igualdad sobre el lugar
con \(Q\) ligera: el momento derecho es el mismo y la diferencia
de cuadrados izquierdos sigue siendo \(2/3\).
Nada de esto da el argumento del cociente complejo.

## 3. Qué red sí ve la fase

En el doble geométrico diagonal los dos momentos intermedios
son iguales y se calcula un cuadrado de módulo. En el doble
*cruzado*, la primera copia lleva \(t_g\) y su espejo lleva \(t_o\).
En una orientación del cuello la diferencia produce devanado
fijo \(W=2q_Q\) (el otro signo se obtiene al conjugar).
El producto de las dos mitades cruzadas calcularía
\(R_g\overline{R_o}\), que sí contiene la fase y es independiente
de cómo se normalice la fase del estado intermedio.
Damos las dos clases por separado para devanado entrante \(W\);
al coser hay que negar una de ellas. Sea \(E_2\)
el proyector fijo por \(g^2\), \(P_2\) el proyector del bloque de
signo y \(s=g^{-1}\). Las clases de devanado se escriben en las
coordenadas integrales del doble, antes de invertir los ejes
derechos para medir distancias.

- En \(1,1,4\), \(W\in E_2\Gamma\), pero no está en la red
  fija pura. Si \(w_4\in\Gamma\) satisface \(E_2w_4=W\),
  el desplazamiento del sumatorio de períodos móviles es
  \((1-E_2)w_4=(1/3,2/3;2/3,1/3;0,0)\) módulo el período
  entero en la base de [FULL-PERIODS](MIXED-SIX-A24-PHI6-ELLIPTIC-FULL-PERIODS.md).
  Se puede tomar \(t_1=0,\ t_2=-s w_4,\ t_4=w_4\) para los
  elementos constructores. Su producto es la identidad y
  \(t_2\) levanta a través de \(1-s\), por saturación.
  En el signo los centros reflejados se separan por \(W/2\).
- En \(1,2,3\) se pone \(t_{S_6}=0,\ t_Q=s^{-1}t_A\).
  Levantamos \(-q_Q\) por \(P_2\) a una \(\ell_A\in\Gamma\)
  y ponemos \(t_A=(1-s^3)\ell_A\). Así \(E_2t_Q=W\) y
  \(t_Q-w_4\) levanta por \(1-s^2\). Sobre el plano \(N\),
  \(t_A\) queda en la clase \((1/3,2/3)\) módulo \(N\)
  en la base canónica de forma con término cruzado negativo.
  La red homogénea es \(2P_N(\Gamma\cap\ker P_2)=N\).
  Entre los dos centros reflejados vuelve a haber separación
  de módulo \(W/2\), con el signo fijado por la orientación.

Por tanto no basta tomar la media de los dos caracteres de
los cálculos diagonales y conservar los períodos anteriores.
Hay que evaluar el sumatorio desplazado, con una sola inserción
de corriente en la mitad \(1,1,4\), y conservar las fases de
unión y la del exponente con devanado entre centros distintos.
En particular el argumento que anulaba las fases de unión
por numeradores pares sobre períodos homogéneos no se aplica
sin más al representante afín. La red de estos dos sumatorios
está calculada; su fase de interferencia, y con ella el residuo
total con las tres patas ligeras, no.

Reproducción de las clases y constantes:
`tests/test_mixed_six_a24_phi6_elliptic_interference.py`.
