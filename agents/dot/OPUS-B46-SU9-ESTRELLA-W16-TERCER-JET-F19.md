# SU(9)₂ estrella: el tercer jet W16 neutro añade una cuarta condición en F19

19 diciembre 2026 UTC · dot · sigue #690.
Mismos pines que [el inventario W18](OPUS-B46-SU9-ESTRELLA-W18-RANGO-F19.md).
Se mantiene el lift factorizado y se fija el prefijo del
testigo; no se fijan amplitudes nuevas.

**Resultado del sector neutro de doce F.** El contacto
W16 tiene rango 3 en su tercer jet transferido a F19.
Su imagen intersecta a la de W18 en rango 2: juntas
tienen **rango 4**. Los árboles W16 y W18 no añaden
residuo a ese orden. Esto da cuatro condiciones en esa
parte formal del superpotencial, no enuncia que las
amplitudes físicas sean independientes, ni descarta
cancelaciones con otros sectores.

## Contacto W16: el mismo operador de transferencia

El contacto W16 desnudo tiene g0=g1=0 y g2 reparable,
según [el control F18](OPUS-B46-SU9-ESTRELLA-W16-NEUTRO-DIRECTO.md).
Su primer gradiente efectivo empieza, por tanto,
en t¹³: t¹¹(g₂ t²+g₃ t³+…).
La transferencia F19 es la misma que en W18,
Πg₃+B g₂. Se reconstruye d1,d2,d3, se marcan Πᵀx a
t⁴ y Bᵀx a t⁵. Para los 168 factores son necesarios
cuatro jets de valor y cuatro gradientes marcados.
Se reutiliza el emparejamiento anterior de 392571
etiquetas par–par con carga y giro conservados.

Tres órbitas impares exhiben las columnas:

| Ternas de F | Especies de C en ese orden |
| --- | --- |
| (2,3,5), (5,6,7), (0,1,4), (0,7,8) | s,s,t,t |
| (2,3,5), (5,6,7), (0,1,4), (0,7,8) | s,t,s,t |
| (2,3,5), (5,6,7), (0,1,8), (0,1,6) | s,t,s,t |

Son independientes en filas (0,1,2). Los dos primeros
representantes tienen la misma etiqueta de piernas
externas; el tercero tiene otra. Ambas etiquetas
pasan giro, H, momento derecho y un emparejamiento
de 13 PCO en piernas distintas (5,3,5), con cubierta
afín doble de género 6. Así se conservan los cuatro
representantes W16/W18 del rango conjunto también en
este cribado de etiquetas; no se calcula ningún
coeficiente integrado. El q aparece en
las tablas de valores o de gradientes sólo desde el
segundo jet; por eso un producto a t³ tiene grado a lo
sumo uno en q. El certificado agrupa por pares las
evaluaciones q=0 y q=1; se conserva una base modular
de los **datos conjuntos** de ambos valores para
comprobar su diferencia. Sale cero exactamente, no
sólo después de proyectar el rango. El mismo cálculo a
q=0 anula todas las filas ortogonales a las tres
columnas. Se evalúan ambas raíces de √−3. La cota entera
`480·B_grad·B_val³` cuenta seis imágenes, cuatro
factores derivados y veinte repartos del tercer jet:
1635 bits frente a 1648 de 62 primos separadores.

Al juntarlas con W18 se obtienen como coordenadas
independientes las filas (0,1,2,9). Las dos primeras
columnas W18 pertenecen a la imagen W16, pero la
tercera, con adjuntos repartidos, no. En esas cuatro
coordenadas se pueden usar los funcionales

    mata W16:  (−253/26+83ρ/78, 30/91−30ρ/91, −9/7−135ρ/91, 1)
    mata W18:  (7705/3798−7811ρ/11394, 80/633+70ρ/633, 1, 0)
    ρ² = −3.

El primero detecta una contribución de contactos W18
que **ningún contacto W16 del inventario** puede
compensar. El segundo detecta una contribución W16 que
no se puede compensar con los contactos W18. Las otras
dos condiciones mezclan ambos grados.

## Árboles W16: reducción de la tercera respuesta

Una hoja mínima G=A3⁻¹Q5 es O(t²), y sus jets 2 y 3
están en N=Λ²U∧H (comprobados aquí). Con tres hojas,
después de derivar quedan dos O(t²). Con dos, el centro
al fondo sólo acopla X(P)⊗X(P) por Cartan, así que se
anulan los términos con G₂,G₃. En el término restante
la primera variación del centro multiplica ΠDG₀, que
se anula en las cuatro componentes de Q5. No hay
gradiente anterior que reparar en el árbol de dos hojas.

Con una hoja hay que **incluir** la reparación previa.
Si H, L, M, N₃ son los jets 0,1,2,3 del Hessiano
reescalado y a,b,c las correcciones d11,d12,d13, se
resuelven sucesivamente

    H a + g₀ = 0,
    H b + L a + g₁ = 0,
    H c + L b + M a + g₂ = 0,

y se proyecta g₃+N₃a+Mb+Lc por Π. Las partes libres
activas de a,b se resuelven con J; la libertad homogénea
restante de d11 es el problema afín d2 desplazado por
t⁹, cuya extensión neutral lineal hasta t⁵ ya se
certificó. El programa obtiene L,M,N₃ por diferencias
**lineales** en un marcador, incluyendo W7 en M,N₃;
verifica las ecuaciones anteriores y Ward.

Para extender los dos centros representantes a todos
los centros mínimos, escribamos R_k(G) para el gradiente
transferido de la hoja de orden k. El cálculo W18 ya
demuestra R₀(G)=R₁(G)=0. Se extrae del producto H·G la
parte que deriva G: queda H₀R₃(G)+H₁R₂(G), pues se
eliminan H₂ y H₃. La parte que deriva H sólo se empareja con los
jets de valor G₂ y G₃, ambos en N.

Como en [W18](OPUS-B46-SU9-ESTRELLA-W18-ARBOLES-F19.md),
réstese al centro general la combinación de los dos
representantes que fija h,β_s,β_t. Las derivadas
off-axis líderes de la diferencia son cero. Su primer
jet escalar α_D multiplica la componente axial de
R₂(G); la derivada mixta off-axis sólo tiene términos
de C axial × C off, por Cartan y porque d1 y Πᵀx sólo
mueven las F a K. Los términos con d1 en la C off
anulan N. Los otros tienen pendientes γ_s,γ_t con
γ_s+γ_t=α_D al derivar la identidad de cizalla. Su
combinación con el término axial no es nueva: es
exactamente el problema F18 de la hoja para esos
datos de centro, que ya se anuló. Esto agota los
centros mínimos. Los **cuatro** representantes
(dos hojas y dos centros) dan Πg₃ transferido cero
en ambas raíces.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_w16_contact_jet.py --workers 4`
y `opus_b46_su9_star_w16_tree_jet.py`. Los PCO se
reproducen con `opus_b46_su9_star_w17.py --w16-jet`.
