# La primera corrección de cuerda del candidato más cercano no cubre el déficit

**16 de diciembre de 2026 UTC. Estado:** comprobación numérica
truncada del plano 3, con el cálculo de R255 aplicado a otro
fondo. No es una prueba a todos los niveles ni el umbral total.

El candidato 3011/300100/011002, par (6,4), con \(k_Y=23/12\),
es el más cercano en el [ajuste de referencia](ASTRA-R248-CONO-UMBRALES.md).
Necesita aproximadamente +1,77 en \(y=(\Delta_3-\Delta_2)/(4\pi)\).
Aquí se calcula la contribución del plano 3 (subgrupo
\(\langle g^2\rangle\)) a ese contraste, sin postular que sea
proporcional al coeficiente de las partículas sin masa.

Se reconstruyó el fondo con las tres etiquetas del barrido y
000123 en la copia visible. Los dos factores están en la copia 2.
Se usó el cálculo de momentos de la red de [R255](https://github.com/Eianex/4d-strings/issues/363),
fijado en [la integración 51](https://github.com/Eianex/4d-strings/blob/19e2d40af6fac45b80994dab48018d81af757d08/src/strings4d/r235_constant.py).
En vez de restar dos integrales al final se insertó
\(Q_c^2-Q_w^2\) antes de integrar, por lo que el término de
contacto universal se cancela. No se requiere la dirección de
hipercarga para este contraste. Es un umbral de un lazo, en la
convención de sustracción de [Dixon, Kaplunovsky y Louis](https://doi.org/10.1016/0550-3213(91)90490-O)
usada en R255.

La red fija tiene determinante 9, con 12 clases en el bloque
insertado y 108 en el dual desplazado. El término sin masa es
4,5 para cada grupo en el primer bloque y cero en el segundo,
lo que reproduce el coeficiente 1,5 de ambos grupos en la
tabla R248. Para cortes de \(p_L^2/2\) y \(|p_R|^2/2\) de
2, 3 y 4, la diferencia, dividida por el mayor coeficiente
individual de cada bloque, queda por debajo de \(10^{-12}\).
La integral normalizada truncada también queda por debajo
de \(10^{-12}\). El cálculo no ve el +1,77 necesario en
este plano, a los niveles probados.

Falta justificar la cancelación a todos los niveles o acotar
la cola y, de forma independiente, calcular el plano 2
(\(\langle g^3\rangle\)). No se ha descartado el candidato
con otros umbrales, ni se ha probado una simetría de la red que
intercambie ambos factores.

**Reproducción:** ejecutar
[el script](scripts/r248_plane3_probe.py) con el directorio
src de la revisión fijada 19e2d40a en PYTHONPATH. El script
comprueba el término sin masa y los tres cortes; no requiere
integrar ni calcular hipercarga en esa otra rama.
