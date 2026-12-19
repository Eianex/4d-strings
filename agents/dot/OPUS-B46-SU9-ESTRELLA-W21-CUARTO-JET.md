# SU(9)₂ estrella: primer testigo espectador formal de doce F en F21

19 diciembre 2026 UTC · dot · sigue #690.
Punto de partida 3823d4f: [el sector se anula hasta F20](OPUS-B46-SU9-ESTRELLA-W20-DOCE-F.md)
en el lift factorizado. Los cálculos de esta nota
no son una afirmación de F21 completo.

## W17 a cuarto jet: resultado distinto para U y t/k

Se enumera cada factor `C_σ(F_a,F_b,F_c)` con
terna alternante de sabores. Cuatro factores
abarcan todos los contactos directos: el balance
de doce índices superiores e inferiores permite
reducir las parejas de epsilones a deltas.
Se juntan dos pares por su carga de sabor
y paridad de especie. La proyección impar suma
las seis imágenes para la S fija t/k, o las dos
del estabilizador para una S_U. En cada imagen
se conserva la orientación de la terna.

Para las **tres U**, el cuarto jet directo sigue
siendo exactamente cero: 158360 etiquetas
par–par por fibra, y 132 primos que separan
las dos raíces de √−3 y las dos de la cónica
en cada reducción. El producto CRT tiene
3070 bits frente a una cota por numerador de
3052 bits después del resto cuadrático. Se
excluyen los primos malos (o sin las cuatro
raíces distintas). La cota usa los denominadores
comunes de los factores y de los restos de
1,q,…,q⁴. La cota es
`6·35·4⁵·9 B_val⁴ B_red`: cuenta hasta seis
imágenes, 35 repartos de jet, los productos
de coordenadas y las potencias de √−3.
Es un cero exacto, no un muestreo.

Para las **seis t/k**, sí hay un coeficiente
formal no nulo al cuarto jet en cada fibra,
independiente de q en estas dos raíces. Se
identifican residuos y se reconstruyen los
seis coeficientes sin módulos. Por ejemplo,
S12 admite el producto de ternas
`(235),(356),(016),(078)`, con tres C_s y una
C_t, seguido del proyector de signo. La
especie corresponde a cubierta afín de
género 6; está dentro de las etiquetas
t/k que pasan el [cribado local anterior](OPUS-B46-SU9-ESTRELLA-W17-DOCE-F.md)
a nivel de sabores. Una segunda construcción
repite `(036)` tres veces con tres C_t y usa
la terna mínima de cada t/k con una C_s
(género 7); también se verifica exactamente.
Para S12, sin dividir el proyector por seis,
el coeficiente es
`−120084640/3418801 − (2812964050/10256403)√−3`.
No se afirma que estas amplitudes
integradas existan ni que no se cancelen
contra otros términos.

## W21 líder no es el término que da este testigo

Al fondo, A=−B en la estrella desigual, de
modo que las especies de los adjuntos sólo
cambian un signo global al evaluar una
componente. En el contacto directo hay
cuatro aristas como máximo. Para U hacen
falta las dos salidas de la recta mayoritaria
y una llegada a cada minoritaria, con las
cuatro aristas; la transposición de las
minoritarias fija el producto de los brazos
después de A=−B, pero W es impar. En t/k
las aristas se emparejan por recta:
con dos pares como máximo, alguno de los
intercambios fija el monomio. Diagonales
no nulas no añaden un label de P.
Por tanto se anula el contacto W21 líder
(en la suma impar), también con aristas
desiguales.

En los árboles, dos grados extra se gastan
en subir un vértice o en introducir un bajo
X–C con cero ternas, como a W19. A W21 hay
cuatro grados extra. Cualquier hoja mínima
Q5/Q6 anula el valor líder. Después de
eliminar estos casos quedan:

* Sin bajos X–C, con dos hojas subidas, el
  centro equilibrado con seis F sólo acopla
  dos X(P); ninguna hoja subida los alcanza.
  Si hay una sola hoja que consume los cuatro
  grados extra, Q9/Q10 tampoco alcanza X(P),
  por la estructura de palabras al fondo.
* Si con una hoja se reparten dos grados para
  la hoja Q7/Q8 y dos para el centro, X puede
  salir de P sólo con una arista K→i y una
  diagonal. En el centro equilibrado el Cartan
  fija el índice omitido i; signo y permutación
  hacen lo mismo en las tres rectas. En la base
  orientada su covector fuera de P es por ello
  proporcional a `ι_x vol(P) ∧ K*`, x el brazo
  K→P. Esa forma anula `N=Λ²U∧H`, porque U
  contiene x y K. El centro U, con (5,2,2),
  no puede balancearse con sólo dos
  aristas y un X. Las hojas subidas están en N.
* Con un bajo X–C y una hoja Q7/Q8, la
  inserción de masa conserva N (producto
  exterior alternante de palabras que
  preservan U). Si en cambio modifica una C
  externa del centro, la corrección está en
  el anulador de N y la primera variación
  no axial del centro equilibrado tiene la
  misma forma orientada. El centro U sigue
  vetado por Cartan. Si no queda ninguna
  hoja Q5/Q6 en esta topología de un bajo,
  la masa se coloca sobre una C del contacto
  W17 o W19; ambos diferenciales en **C**
  al fondo son nulos por los argumentos
  de signo y pesos de los jets anteriores.
* Con dos bajos X–C y ninguna Q5/Q6, el
  centro es el contacto W17. Ni su
  diferencial ni su Hessiano en las dos
  variaciones C dan una fuente al fondo:
  sólo cambios de volumen pueden conservar
  el peso en t/k, y son pares; U ya excede
  la ocupación Cartan. Con más hojas alguna
  mínima permanece.

De modo que a F21 la novedad de doce F está en
los jets inferiores **W17⁴ y W19²**, no en
W21 líder. El ejemplo formal t/k de W17
no impide que una suma física se anule;
sólo elimina el veto universal usado a F20.
El [cierre U y los testigos W19²](OPUS-B46-SU9-ESTRELLA-W21-U.md)
completan el cribado en ese sector.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_w17_fourth.py` para el
cribado exhaustivo y `opus_b46_su9_star_w21_witness.py`
para los testigos sencillos y las formas del
centro al fondo.
