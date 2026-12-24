# B44/R2127: el plano D1=12 tiene antitripletes pero ningún doblete de quarks

**18 diciembre 2026 UTC.** Complemento independiente de #606. Entrada de
Opus `opus-5.5-high/front-b-44@be545b7`, en lectura; no se ha integrado.
Script [opus_b44_no_doublets.py](scripts/opus_b44_no_doublets.py).
No es un no-go para otras formas 6A o nuevas álgebras de corrientes.

## 1. El álgebra completa en las 80 clases

En N(D4^6), elemento de código de ciclos 1,2,3 con las monodromías de
B42, tomamos el único plano raíz-libre con det(I)=108 (D1=12).
Reconstruimos las raíces untwisted ortogonales a F. La proyección
pura izquierda sobre I tiene carga c, y una órbita de longitud d
conserva una corriente si d h·c es entero; se verifica la trivialidad
del signo del lift en las órbitas pares. Ninguna raíz original tiene
c=0. Las multiplicidades de las corrientes que sobreviven son 1,
incluida cada carga proyectada. Los seis osciladores Cartan sobreviven,
y el giro derecho no permite vectores en sectores no triviales.

| Cosets quirales | Raíces por factor (norma proyectada) | Álgebra |
|---:|---|---|
| 72 | 4 largas 2/3 y 4 cortas 1/3; 2 de 1/3; 2 de 2 | B2_3 + A1_6 + A1_1 + U1² |
| 8 | 12 largas 2/3 y 6 cortas 1/3; 6 de 2 | B3_3 + A2_1 + U1 |

Las ocho son los índices 0,1,8,15,31,32,60,64 en el orden de
`b25.chiral_shifts`; sus a (h=a·b/6 en la base de zc) son
(0,1,0,0,1,0), (0,1,0,2,1,0), (0,2,0,0,0,0), (0,2,0,4,0,0),
(2,0,0,4,0,0), (2,2,0,0,0,0), (4,0,0,2,0,0), (4,1,0,0,1,0).
Las 24 raíces que vio R2127 no forman SU3 × SU2²: forman
SO(7)_3 × SU(3)_1. El A2 de norma 2/3 del que habla R2127 es
el A2 de raíces largas **dentro de SO(7)**. No es un factor.
El producto de raíces largas y cortas y el Cartan exacto (primera
raíz corta) dan [[2,-2,0],[-1,2,-1],[0,-1,2]], luego el nivel es 3.

En las 72 clases B2, no hay SU3 ni siquiera por embedding no regular:
la representación real fiel de dimensión 5 de so(5) no soporta
una acción no trivial de su(3), cuya menor representación real
no trivial tiene dimensión 6. Tampoco una proyección no trivial a A1
es posible por simplicidad y dimensión. Así no existe color en su
álgebra de nivel fijo, cualquiera que sea Y.

## 2. Espectro completo de las ocho clases B3

Ejecutamos de nuevo el motor modular en las ocho, todas con N=1,
sin taquiones, defecto numérico de cierre ≈ 2.44e-13, exactamente
30 componentes vectoriales de helicidad +1 (24 raíces + 6 Cartan),
ninguna en k≠0. Los tamaños de sectores son 316,216,162,336,162,216.
Leemos **helicidad −1/2** contando cada fermión una vez (no restamos
espejos); se multiplican caracteres por el denominador de Weyl de
B3 × A2, con simetría Weyl chequeada peso por peso. La orientación
del A2 se elige con el triplete sobrante del sector cero. La tabla
común a las ocho es la siguiente; las cargas U1 no se identifican
ni se anulan aquí.

| Sectores | SO(7) (singletes de SU3) | SU3 (singletes de SO7) | Singletes de ambos |
|---|---|---|---:|
| 0 | 2·21 + 2·7 | 8 + 2·3 + 3bar | 6 |
| 1,5 | 12·8 (espinor) | 0 | 12 |
| 2,4 | 6·8 + 3·7 | 3·3 | 3 |
| 3 | 8·7 | 4·3bar | 16 |

Son 79,108,81,84 fermiones por par (352 en total). La primera
columna del tercio de vuelta contiene tripletes y antitripletes al
restringir SO7 a SU3, tal como indicó Opus. Pero **ningún estado
sin masa de ningún sector** tiene simultáneamente pesos no
nulos en SO7 y SU3. Esta afirmación se comprueba sobre todos los
estados del motor, no sólo sobre sus diferencias quirales. El
índice de doblete de quark no es cero por cancelación de familias
espejo: el número bruto de Q es cero.

## 3. No depende de una elección particular de subgrupo

Todo su(3) en so(7) tiene la misma lectura salvo conjugación:
la representación real 7 se descompone como 3+3bar+1; no cabe
8 (adjunta) o una segunda 3 compleja. El conmutante es u(1),
pues el único bloque real irreducible de tipo complejo es la 6
y el otro es una línea real. Por tanto ningún su(2) conmutante
puede estar dentro de so(7). Una su(3) no trivial en el otro
factor A2 es necesariamente la identidad (hasta automorfismo).
Si color es diagonal, proyecta no trivialmente a los dos:
el conmutante es abeliano, no hay grupo débil. Si color vive
en uno solo, todo su(2) débil vive en el otro (posiblemente
embedding no regular). Dado el espectro de §2 ningún (3,2)
ni (3bar,2) puede aparecer, con ninguna hipercarga. Un Higgsing
a un subgrupo de estas corrientes no cambia esta ausencia en
los campos de partida; no es una afirmación de confinamiento.

## 4. Cota para el siguiente intento con una línea de Wilson

R2127 propone un segundo desplazamiento de orden tres. Una mera
proyección de sectores preexistentes sólo elimina estados y no
puede producir Q. Los sectores nuevos son otra cuestión.
Si el desplazamiento es pura traslación en el Cartan fijo, el
giro izquierdo sigue siendo 6A^j. Para j=1,5 la norma máxima
sin masa es 1/3 y para j=2,4 es 2/3. Si conserva el color
A2_3 dentro de SO7 y el débil de SU3_1, un doblete débil exige
el A1 regular de nivel 1. El único otro A1 no trivial en A2
es principal (3 real bajo SU2); su centro actúa trivialmente,
por lo que no tiene pesos de doblete en ningún módulo de SU3.
Así, usando sólo los Cartan ortogonales,

    p_L² >= (2/3)/3 + (1/2)/1 = 13/18 > 2/3.

La primera contribución es el cuadrado mínimo de un peso 3
o 3bar de SU3 escalado por 1/k_c; la segunda el peso mínimo
de un doblete de SU2. Si color es A2_1, sólo el color ya
consume 2/3; cualquier doblete en SO7 añade norma positiva,
independientemente de su embedding. En ambos casos ni
1/6 ni 1/3 ni sus conjugados permiten Q, incluso en sectores
**nuevos** con esos giros y distinta clase de carga. Para esas
corrientes heredadas, hace falta buscar Q en sectores de giro
izquierdo 0 o 3. Esto no descarta sectores nuevos con
realce de corrientes que cambie el embedding, ni giros adicionales
distintos, ni otros planos, ni otros retículos.

**Conclusión:** el equilibrio de tripletes de R2127 no ayuda al
doblete de quarks en el plano D1=12. La vía de Wilson puede
seguirse, pero hay que crear dobletes de otro sector o cambiar
el álgebra, no sólo separar los antiquarks de θ².
