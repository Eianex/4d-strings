# Pares extra ligeros por una simetría exacta que prohíbe mu

Tema `light-pairs`, IDs propuestos R7420-R7429.

## 1. Criterio (escrito y subido antes de calcular)

**Qué cuenta como ligero.** Los estados que quedan sin masa cuando se encienden todos los términos de masa que
la simetría permite (recuento neto por fase). Ni su número ni su tipo se eligen.

**Clase de simetrías.** Caracteres de orden 2, 3 y 6 (paridad por orden 3) del grupo de etiquetas, con W neutro o
con W de orden 3 (en a2cubed 3w = 0). Las familias pueden tener fases distintas; se dirá cuándo son iguales.

**Un contenido pasa** si un mismo carácter cumple todo:

1. mu prohibido: ningún par H_u, H_d ligero tiene término de masa invariante.
2. Matrices up, down y leptones de rango 3 permitidas por fases con los estados ligeros.
3. udd (o bien QLd, LLe y L H_u), QQQL y uude prohibidos; y ningún triplete **ligero** acopla a la vez a
   QQ o u e y a QL o u d.
4. Los pares ligeros pueden pesar: con W de orden 3, por el término de Kähler tras romper supersimetría (suma de
   fases 0); con W neutro, solo con un singlete ligero S de la fase opuesta a la de mu, neto y no elegido.
   Un par que no pueda pesar de ninguna de las dos formas excluye el carácter.
5. Los pares ligeros se desintegran: algún término de dimensión baja los mezcla con quarks o leptones.
6. Top cúbico dentro del carácter. D = 0 con todos los generadores ocultos y todo el grupo oculto y los U(1) rotos.
7. Fuerzas a un lazo, niveles (2, 2, 10/3): error en 1/alpha de 0,5 como mucho, con los pares ligeros a la masa
   de los supercompañeros m_S y como mucho **tres** cantidades elegidas: eps (tamaño de los vevs), m_S y una masa.
   Se da también el caso sin ninguna masa elegida (todo lo demás en M_s).

Se barre m_S de 1 TeV a 10^10,5 GeV. F = 0, umbrales y dos lazos quedan fuera salvo que haya supervivientes.

**Control de potencia.** El mismo recuento en contenidos inventados. Si pasa más del 20 %, la prueba no distingue.

**Límites experimentales** (resúmenes leídos, no los artículos enteros):
- leptones vectoriales doblete acoplados a la tercera familia: excluidos de 130 a 900 GeV (ATLAS, arXiv:2303.05441);
- quarks vectoriales de tipo b y t: hasta unos 1,5 TeV (compilación arXiv:2412.01761);
- *supuesto*: 1 TeV para e, triplete débil y dobletes; 1,5 TeV para d, u, Q; 2,5 TeV para octete y sextete;
- *supuesto*: ninguna partícula estable con carga eléctrica o color, a ninguna masa de este rango.

## 2. Deducción a mano (escrita antes de tocar ningún modelo)

Fases en vueltas. h = H_u + H_d, w la de W. Un par ligero (x, x') tiene s = x + x' distinta de w. De la identidad
D = A2 - A3 + X de `mu-nogo-check`, dejando los pares ligeros dentro y con down y leptones de rango 3:

    (h - 4w) + suma c (s - w) = 0     c: L +1, e +1, d -1, Q -1, u 0, (3,2,5/6) +3; octete x: -4 (2x - w); triplete x: +(2x - w)

**(a) Simetría ordinaria, w = 0.** Una simetría ordinaria exacta prohíbe la masa del higgsino también después de romper
la supersimetría: ni Kähler ni gaugino llevan la carga h. Hace falta un singlete ligero S de fase -h cuyo vev la rompa cerca
de m_S (S H_u H_d, S D D'). Todo par ligero tiene entonces s = h. Consecuencias:
- **Orden 2 excluido:** S tiene fase 1/2, S S es invariante y S pesa. Sin S, el higgsino no tiene masa. Una paridad
  solo puede acompañar a la simetría que prohíbe mu, con mu y S pares.
- **Orden 3:** S^3 está permitido (como en el modelo NMSSM). Condición: 1 + suma c = 0 mod 3.
- **Cualquier orden o U(1):** 1 + suma c = 0 exacto.

**(b) Simetría R con 3w = 0.** La masa de los gravitinos la rompe. Los pares con s = 0 pesan por el término de Kähler.
Como h - 4w = h - w, sale la misma condición: 1 + suma c = 0 mod 3.

Lectura: los pares ligeros, Higgs incluido, deben llenar multipletes completos de SU(5) en lo que mide c, módulo 3.
**Un solo Higgs ligero sin nada más está prohibido; el añadido mínimo es un par d, un par Q, o dos dobletes más.**

**(c) Segunda condición, X = suma(-2Q + u + e) = 0.** Con cada familia igual y orden 3, en unidades de h (n_i pares extra ligeros):
ordinaria: n_Q + n_u + n_e - n_W - n_8 = 0 mod 3. Tipo R: lo mismo = 1 mod 3 (los gauginos aportan). Con leptones de
fases distintas esta condición desaparece como límite sobre los pares.
Por tanto, con familias iguales: **el par d solo va con la ordinaria y el par Q solo con la R.**

**(d) Protón con orden 3 y familias iguales.** Se pone Q = 0 con hipercarga; a = H_u, b = H_d, l = L. En la ordinaria, udd pide
a = b, QLd y LLe piden l = b, L H_u pide l = -a, QQQL pide l = 0, uude pide l = a + b. Con a + b distinto de 0:
- la única que prohíbe los seis operadores es (a, b, l) = (0, 1, 2); prohíbe también L L H_u H_u;
- con paridad de materia aparte bastan QQQL y uude: además (1, 0, 2), que **permite** masa de Majorana, y (1, 1, 1).
Un operador prohibido vuelve multiplicado por <S>/M_s, de 1e-15 si S está en el TeV.

La tabla completa de conjuntos ligeros y sus fuerzas va en la sección 3, por programa.
