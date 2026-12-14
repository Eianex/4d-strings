# Orden 6: cuándo la graduación impide una dirección de volumen

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** cómputo exacto de caracteres en los 23 modelos
marcados de la serie A, y una obstrucción condicional
a una fase de gran volumen. No excluye geometrías
que rompan la graduación o la realicen de forma no geométrica.

El [Yukawa con tres osciladores de Gepner](MIXED-SIX-GEPNER-SINGLET-YUKAWA.md)
no requiere elegir una geometría interna. No demuestra
por sí mismo que la teoría carezca de una. Aquí se puede
separar un problema más preciso: si una descripción
geométrica puede conservar, como simetría geométrica,
la graduación ligada a los estados marcados.

## 1. Para buscar volumen hay que fluir el estado, no sólo renombrarlo

En \(G\times\langle J\rangle\), escribimos un sector como
\(gJ^a\), con \(J=\omega\mathbf1\),
\(\omega=e^{2\pi i/3}\). La simetría cuántica \(Q_J\)
multiplica ese sector por \(\omega^a\); es el carácter
del orbifold trivial sobre \(G\)
([Brunner–Hori, ap. C.4](https://arxiv.org/abs/hep-th/0208141)).
Los operadores de N = 2 usados para formar los
descendientes marginales están en el sector identidad
y no alteran ese carácter.

El entero \(h^{1,1}\) se lee del grado B \((2,1)\),
pero un primario marginal de tipo Kähler en la SCFT
tiene cargas NS \((-1,1)\). Para pasar de uno a otro
se usa el **flujo espectral izquierdo \(-1\)**:
\(h=1,q_L=2\mapsto h'=1/2,q_L'=-1\) para \(c=9\).
Esto importa para el carácter: el operador de flujo
izquierdo \(+1\) tiene cargas \((3,0)\), y el
proyector lo coloca en el sector \(J^2\) en todos
los casos. Su adjunto, flujo \(-1\), pertenece a
\(J\). La carga de graduación de la dirección
**física** cambia de \(a\) a \(a+1\bmod3\).

De forma equivalente, el operador de flujo puede
rotarse por \(Q_J\). El paso de la notación de Hodge
al anillo quiral no es entonces un isomorfismo
equivariante sin esa torsión de carácter.
El conjugado físico se obtiene de \((1,2)\) fluyendo
a la derecha por \(-1\), que cambia \(a\) a \(a+2\).
La prueba verifica la conjugación de caracteres
después de estos desplazamientos.
Para flujo y cargas, véase
[Lerche–Vafa–Warner](https://doi.org/10.1016/0550-3213(89)90474-4).

## 2. Quince cúbicos protegidos, doce sin volumen invariante

En los 23 levantamientos sin torsión discreta el
recuento exacto no encuentra ninguna clase
\((2,1)\) con \(a=0\). **Eso no significa** que
todos carezcan de un modo Kähler invariante: las
clases con \(a=2\) se vuelven invariantes al fluir.
En la tabla, I–IV y \(\lambda,\sigma\) son los de la
[clasificación monomial](MIXED-SIX-MONOMIAL-CUBIC.md).
Las columnas de multiplicidad corresponden a
direcciones Kähler complejas (el conjugado no se
cuenta por segunda vez).

| Familia | Parámetros | Acciones | \(h^{1,1}\) | Kähler neutras bajo \(Q_J\) | Cúbico marcado no nulo |
|---|---|---:|---:|---:|---|
| I | \(\lambda=0\) | 3 | 1 | 0 | Sí |
| I | \(\lambda\ne0,\ \sigma=0\) | 2 | 4 | 3 | No |
| I | \(\lambda\ne0,\ \sigma\ne0\) | 4 | 4 | 1 | No |
| II | \(\lambda=0\) | 1 | 1 | 0 | Sí |
| II | \(\lambda\ne0\) | 2 | 4 | 1 | No |
| III | \(\lambda=0\) | 1 | 3 | 2 | Sí |
| III | \(\lambda\ne0\) | 2 | 3 | 0 | Sí |
| IV | \(\lambda=0,\ \sigma\ne0\) | 2 | 3 | 2 | Sí |
| IV | \(\lambda\ne0,\ \sigma=0\) | 2 | 1 | 0 | Sí |
| IV | \(\lambda\ne0,\ \sigma\ne0\) | 4 | 3 | 0 | Sí |

Por ejemplo, en la fila I pura la única clase
\((2,1)\) está en \(AJ\). La deformación Kähler
física está en \(AJ^2\), con carácter \(\omega^2\),
y su conjugada tiene carácter \(\omega\). La
[obstrucción infinitesimal encontrada antes](MIXED-SIX-GEPNER-HODGE.md)
era correcta, pero no se puede trasladar su fase
del representante B a la deformación marginal sin
hacer este desplazamiento.

Hay una razón para elegir \(Q_J\) y no un carácter
mezclado con \(z\). Todo carácter del grupo actúa
por \((-1)^{\epsilon f}\omega^{uj+va}\) sobre
\(t^i A^f z^jJ^a\): el abelianizado de \(\mathrm S_3\)
sólo recuerda el signo de \(A\). Para fijar
**individualmente** las tres patas protegidas
\(r,B,A\) con \(a=0\), \(A\) impone
\(\epsilon=0\), y \(B=tz\) impone \(u=0\).
Los únicos caracteres no triviales que quedan
son \(Q_J\) y su inverso. Esto no es una
clasificación de todos los defectos posibles:
si sólo se pide conservar el producto cúbico
sin fijar cada pata, los caracteres de los
factores se pueden compensar. Tampoco equivale a
identificar sin más la acción de la simetría
cuántica en cada polarización heterótica.

## 3. La consecuencia geométrica precisa

Una fase geométrica de gran volumen con una
simetría holomorfa que actúa geométricamente
tiene por lo menos una dirección Kähler neutra:
el escalamiento \(g_{i\bar\jmath}\mapsto L^2
g_{i\bar\jmath}\) del propio tensor métrico.
Si la simetría es una isometría holomorfa
preserva ese tensor y su forma de Kähler; un
cambio global de escala los conserva también.
En una fase de sigma modelo Calabi–Yau, esa
deformación corresponde al rayo de área y
volumen de su cono Kähler
([Aspinwall–Greene–Morrison](https://arxiv.org/abs/hep-th/9309097)).
No se exige que la simetría fije la forma
holomorfa de volumen; basta que preserve
la estructura compleja y la métrica.

Por tanto, el punto de Gepner de 12 de las
15 acciones con cúbico no tiene esa dirección
invariante. En cualquier tramo conectado
en que se transporte \(Q_J\) como simetría y
el espacio de estos marginales forme un
haz de rango constante, el rango invariante
no puede cambiar: es la traza del proyector
\((1+Q_J+Q_J^2)/3\) y es un entero continuo.
No hay un tramo de ese tipo desde estos puntos a
una región de gran volumen que realice \(Q_J\)
geométricamente. Si se rompe la simetría,
se pasa por una singularidad o un cambio de rango,
o se la realiza mediante una dualidad no
geométrica, el argumento no decide nada.
En las tres acciones con dos direcciones neutras,
la prueba tampoco **construye** una fase de gran
volumen.

Es una obstrucción a una ruta de deformación
**con graduación conservada**, no a toda
compactificación posible. Se aplica al modelo
donde se obtuvo el Yukawa de tres osciladores,
pero no demuestra una teoría intrínsecamente 4D
sin las hipótesis de familia discutidas antes.

**Cómputo reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_quantum_volume. Se proyecta cada sector de la
tabla en el anillo de Eisenstein, se verifica la ubicación
de los operadores de flujo y sólo entonces se cuenta el
subespacio con carácter trivial.
