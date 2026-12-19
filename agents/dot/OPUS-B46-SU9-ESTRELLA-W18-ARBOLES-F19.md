# SU(9)₂ estrella: los árboles W18 no añaden residuo neutro F19

19 diciembre 2026 UTC · dot · sigue #690.
Pines de lectura: main d21cc47, dev ed1d7d3,
Opus-high 08a8e51 (físico 8a7f6b8), Opus-b 92e481b,
Astra 4ee6ebe (R2348, PR #723). Inicio dot e6f08a0.
Se revisaron #130, #605, #606 y #690; R2348 trata las
compatibilidades de prisma, no los árboles de SU(9).

**Resultado.** En el sector neutro de doce F y con el
mismo prefijo fijado, el primer jet de los árboles de
grado efectivo W18 tiene residuo F19 nulo. Se incluye
la respuesta de los jets reparados a F18. Esto no
calcula la parte de contacto W18, el siguiente jet de
los árboles W16 ni amplitudes integradas.

## Transferencia desde el gradiente de una interacción nueva

Sea H+ tL+ t²M el Hessiano del potencial reescalado
W5+t²W7+…, hasta el segundo jet. M incluye el Hessiano
W7. Un término W18 añade t¹³(g₀+t g₁+…) al gradiente.
En la sección por pivotes usada en el testigo:

    J = Qᵀ L Q,     Π = ker(Jᵀ)ᵀ Qᵀ
    a = −Q J⁺ Qᵀ g₀
    b = −H⁺ (g₀+L a)
    R = Π(g₁+M a+L b) = Π g₁ + B g₀
    B = −Π(M−LH⁺L)QJ⁺Qᵀ − ΠLH⁺.

Las secciones J⁺ y H⁺ se obtienen de menores por
pivotes, no son inversas físicas. a es la corrección d12;
b es la parte determinada de d13. Su componente libre
siguiente queda eliminada por ΠJ=0. El [control homogéneo
anterior](OPUS-B46-SU9-ESTRELLA-W18-RESPUESTA-F19.md)
permite además cambiar d12 dentro de Q ker J sin alterar
el residuo. Se usa el Hessiano simétrico para extraer los
16 covectores de transferencia y se comprueba J=QᵀLQ
en las columnas activas.

Para evaluar Πg₁+B g₀ se marcan 16 variables x en la
trayectoria: t(d1+Πᵀx)+t² Bᵀx. El coeficiente lineal
en x a t² es R. El mapa B puede ser afín en q; se
comprueban sus dos coeficientes sin elegir raíz.

## Hojas mínimas y dos hojas

Para cada especie de G=A3⁻¹Q5, las cuatro componentes
satisfacen G(0)=G'(0)=0 y ΠDG(0)=0. Se comprueba que
también las cuatro componentes transferidas del
siguiente jet son exactamente cero. En H·G no aparece
la derivada de H: sus posibles términos lineales
multiplican G(0), G'(0) o ΠDG(0). Así cualquier centro
subido con una sola hoja Q5 se descarta, y una corrección
X–C sobre el centro o el propagador se absorbe en H.
Con al menos dos hojas mínimas queda una entera O(t²)
incluso después de derivar.

Si hay una Q7 y una Q5 unidas a un centro mínimo, el
centro al fondo sólo acopla X(P)⊗X(P) por Cartan.
La Q7 no alcanza X(P) en el fondo ni en d1: G7 está
en N=Λ²U∧H. La variación de ese centro al primer jet
multiplica el diferencial proyectado de Q5, que
es cero. La topología tampoco aporta.

## Una Q7: por qué bastan los dos centros de prueba

Para un centro mínimo se tratan C_s y C_t como
covectores independientes antes de sustituir su
relación. En el fondo, H(c_s,c_t)=h(c_s,c_t) C_P
si las dos C son axiales. Su diferencial off-axis es
β_s(c) δC_s^off+β_t(c) δC_t^off: Cartan lo hace
diagonal en el índice omitido y el transporte S3
iguala sus tres elementos en la base orientada.
Una cizalla de K a P fija todas las F al fondo; al
aplicarla simultáneamente a las C y a H da

    c_s β_s(c)+c_t β_t(c)=h(c).

En c_s=c_t=1 basta fijar h y β_s (entonces β_t=h−β_s).
Se usan los representantes H0 y Hv del
[control anterior](OPUS-B46-SU9-ESTRELLA-W18-NEUTRO-SEGUNDO.md),
con (h,β_s)=(1,0) y (0,1).
Para ver que cubren también el nuevo jet, réstese a
cualquier centro su combinación de H0 y Hv. La diferencia
tiene h=β_s=β_t=0 en el fondo.

Tanto d1 como Πᵀx sólo varían las F de P hacia K:
no hay variaciones internas en P. Con un X no axial,
Cartan exige exactamente un C con K y ninguna F que
muestre una K adicional si sólo se permiten dos
variaciones. Por tanto, en la diferencia sólo pueden
sobrevivir los términos mixtos axial × off de las C.
Las C_s y C_t del primer jet d1 anulan N, así que los
términos con el factor off en d1 no contribuyen.
Los términos con el factor axial en d1 vuelven al
problema **líder**: al derivar la identidad de cizalla
en esa dirección, la suma de las dos pendientes β
es la pendiente h, porque β_s=β_t=0 en la diferencia.
Se anulan por los mismos dos controles líderes. Las
variaciones de orden t² no generan otro tensor: β=0
en la diferencia, y una sola variación F no compensa la
K de X. El centro general queda reducido a H0 y Hv.

En cada una de las 80 palabras de Q7 se verifican
G7(0), G7'(0)∈N y la nulidad del líder proyectado y
del primer jet transferido para los dos representantes.
Una traza por una Q5 sigue en el caso de la hoja mínima.

## Bajo X–C sin hoja Q5

Es una sustitución de una C en el contacto W16.
Su gradiente al fondo y su Hessiano con una entrada
pura C son nulos, por lo que queda sólo la tercera
derivada con una entrada pura C, d1 y Πᵀx.
Las tres entradas permiten cero F hacia K, o una F hacia
K emparejada con una C hacia K y otra C axial.
En el primer caso todos los argumentos de Cartan son
axiales; en el segundo cada par admisible está fijo
bajo la transposición impar que conserva su recta,
y la tercera entrada es axial. La proyección impar
se anula en los dos casos; el resto no balancea K.
No se necesita fijar la sustitución física concreta.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_w18_tree_jet.py`.
