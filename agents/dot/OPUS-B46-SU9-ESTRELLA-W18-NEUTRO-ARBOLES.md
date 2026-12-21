# SU(9)₂ estrella: también los árboles neutros W18 de doce F

19 diciembre 2026 UTC · dot · sigue #690.
Punto de partida 6b21739:
[contacto W18 directo](OPUS-B46-SU9-ESTRELLA-W18-NEUTRO-DIRECTO.md).
W16 neutro de doce F quedó cubierto
[directamente](OPUS-B46-SU9-ESTRELLA-W16-NEUTRO-DIRECTO.md)
y por [árboles](OPUS-B46-SU9-ESTRELLA-W16-NEUTRO-SEGUNDO.md).

**Resultado.** Los árboles neutros de doce F que
pueden entrar a W18 no obstruyen F18 en el mismo
gráfico. Para una hoja Q5 se verifica el
diferencial de las **cuatro** componentes después
de la inversa cúbica, no sólo X(P). Para una hoja
Q7, 80 palabras y los dos datos del centro neutro
dan proyección exactamente nula al conúcleo J.
Así el nuevo sector neutro de doce F no obliga
a fijar a cero sus coeficientes W16 o W18 en
el modelo formal con el lift factorizado.

## Dos grados por encima del umbral

Hay un vértice alto con cuatro C. Cada vértice
bajo con cero ternas F consume dos grados extra
y contiene una pareja X–C. A W18 hay o bien
un solo vértice bajo de ese tipo, o bien todos
los bajos tienen tres F y un único vértice
cae dos grados por encima de su mínimo.
Los incrementos de un grado no se reparten:
cada hoja con tres F lleva un número impar de
adjuntos, y el centro un número par.

**Sin bajos X–C.** Si se sube el centro y hay
dos hojas o más, dos Q5 nulas al fondo hacen
nulo el gradiente. Si se sube una hoja de un
árbol de dos hojas, el centro lleva seis F
y sólo puede acoplar dos X(P). Q7 no alcanza
X(P) al fondo. Derivar cualquiera de las
dos hojas deja por tanto un factor nulo.
Con más hojas quedan dos Q5 mínimas.

Con una hoja hay dos opciones:

* Centro subido, hoja Q5. El gradiente sólo
  puede derivar la hoja. Cualquier componente
  del covector del centro acopla un diferencial
  ya nulo en el conúcleo.
* Hoja Q7, centro mínimo. El centro líder sólo
  alcanza X(P). Su diferencial no axial se
  reduce a los dos datos del centro introducidos
  para [W16 segundo jet](OPUS-B46-SU9-ESTRELLA-W16-NEUTRO-SEGUNDO.md).
  Las derivadas axiales desaparecen porque Q7
  no alcanza X(P) al fondo. Se verifica el
  gradiente de las dos combinaciones para cada
  reparto de tres adjuntos y cada palabra A/B.
  Una traza de dos adjuntos por una hoja Q5 ya
  está cubierta por el primer control.

**Con un bajo X–C.** Si hay al menos dos
hojas Q5, el gradiente al fondo vuelve a
anularse. Si hay una sola hoja Q5, cualquier
corrección del propagador o del centro sólo
multiplica su diferencial, cubierto en las
cuatro componentes. Si no hay hojas Q5,
el grafo es una corrección de C sobre el
contacto directo W16. El gradiente del
contacto W16 al fondo es cero, y su Hessiano
anula toda variación pura de C: una C de
volumen es trivial y requeriría una dirección
de signo de peso Cartan cero; una C con K
sólo se empareja con un F en K de la recta
que se omite. Esos pares de coordenadas
transforman por permutación, sin signo.
Así tampoco entra el gradiente de este árbol.

## Alcance

La anulación se refiere al conúcleo de J,
no a la ausencia de toda interacción.
Ward y un ajuste d12/d13 absorben el gradiente
permitido. A F18 d12 no modifica W6 a t¹²,
por el primer diferencial bruto nulo, ni
las fuentes superiores de tres F, que ven
jets de menor orden. El inventario no verifica
otros términos neutros con tres F, los
nuevos grados a F19 ni acoplamientos físicos.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_w18_trees.py`.
