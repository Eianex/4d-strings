# W18: triplicar la franja holomorfa cambiando una dirección de momentos

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Se mejora la [franja centrada original](OPUS-B46-SU9-ESTRELLA-F19-FRANJA-G5.md)
de $|\operatorname{Re}s|<1/12$ a **$|\operatorname{Re}s|<1/4$**
para una familia escalar del mismo bloque. Con
$\lambda=1/24$ la cota completa es
**$-1/4<\operatorname{Re}s<5/13$**. En $s=0$
el integrando físico, el canal fijado y la prescripción
no cambian. Fuera de cero no se identifica el
multiplicador escalar con el correlador de momento
finito que incluye PCO de espacio-tiempo.

## Trayectoria con todas las piernas no nulas

En la [trayectoria de umbral](OPUS-B46-SU9-ESTRELLA-F19-UMBRAL-G5.md)
sólo se reemplaza n por $\lambda n$ en las F, con
$0<\lambda\le1/3$. Las otras direcciones nulas u,v,
su producto $-u\cdot v=1$, y el par de fermiones
axiales no cambian. Las 18 piernas son nulas y se
conserva momento, pues cada sabor tiene cuatro
marcas y sus coeficientes en n son $1,1,-2$.
En los 128 divisores marginales la terna tiene
coeficiente total n cero y $K^2/2=1$, independiente
de λ. Por tanto todos ganan la misma potencia
Re(s) que en la trayectoria original.

Para cada corte, A,B,C denotan las sumas de
coeficientes en n,u,v, antes de escalar n.
Más generalmente, con $x=-n\cdot u$,
$y=-n\cdot v$ y $-u\cdot v=1$ normalizado,

    K²/2 = −(AB x + AC y + BC).

Para nuestro cambio, $x=y=\lambda$.
Se reúnen las 131 053 divisiones en 183 pendientes
distintas $(AB,AC,BC)$, manteniendo la menor
brecha de cada una. La verificación racional
muestra, para los extremos λ=0,1/3, que
$|AB\lambda+AC\lambda+BC|\le4\gamma$
en la cota angular de todos los cortes. Cada
desigualdad es lineal en λ después de tomar
ambos signos, y por tanto vale en todo el intervalo. De hecho la
misma comprobación separa los dos signos: la peor
razón del lado positivo es $12(1+2\lambda)/5$,
siempre alcanzada por un corte de ocho piernas
con pendiente (4,4,4) y brecha $5/3$. La cota es
$-1/4<\operatorname{Re}s<5/[12(1+2\lambda)]$.
Con $\lambda=1/24$ ningún momento externo desaparece.

La anchura centrada $1/4$ es óptima **para estas cotas
y estos coeficientes en tres rayos**. Un corte formado
por tres F (una de cada sabor) y dos fermiones axiales
tiene pendiente $(0,0,-4)$ y brecha angular 1.
Forzosamente llega a cero en Re(s)=−1/4 sin
importar $x,y$. Al subir λ por encima de 1/3,
un corte F₆ con una C axial tiene pendiente
$(0,-4,0)$ y brecha $1/3$, así que esa garantía
centrada se hace más estrecha. Esto no localiza
un polo ni excluye una cota mejor usando
cancelaciones adicionales.

## Parte sin promedio

Para los cortes no marginales, la máxima razón
$(AB\lambda+AC\lambda+BC)/\Delta_{\rm cruda}$
es $24(1+\lambda)$: se verifica en λ=0 y λ=1/3,
y la misma recta la alcanza en un corte de ocho
piernas. El corte fuerza esa razón porque su
pendiente es (2,2,4) y su brecha cruda es 1/6.
Los 128 marginales crudos ya tienen K²/2=1.
Por tanto se prueba convergencia absoluta antes
del promedio para

    0 < Re(s) < 1 / [24(1+λ)] ,

en particular $0<\operatorname{Re}s<1/25$
si $\lambda=1/24$. A cero se usa el promedio
[de ramas](OPUS-B46-SU9-ESTRELLA-F19-SEMIGIROS-G5.md)
o su límite de corte. El valor real sigue abierto.
La [tasa refinada de corte](OPUS-B46-SU9-ESTRELLA-F19-TASA-CORTE-G5.md)
sobre las cadenas proyectadas no cambia al escalar n.

```sh
PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_radial.py
```

No se necesita un optimizador numérico para verificar
los extremos certificados.
