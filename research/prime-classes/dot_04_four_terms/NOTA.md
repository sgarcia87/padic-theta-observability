# Cuatro términos en el primer intervalo excepcional theta

Se mantiene la escala pi^(p²−1)=−p del [manuscrito theta local](https://github.com/sgarcia87/padic-theta-observability/blob/main/docs/THETA_CONSOLIDATED.md). Sean d par y p>d primo, con r=p mod d > d/2 y p²≡−1 mod d. En esta clase r=−p^(-1) mod d. Notación: D=p²−1, N=D+p, M=2D+p, e=d ceil(p/d), a=p²+1, b=ep, c=(e+d)p. La coordenada puede ser cualquier serie estricta integral phi. C_n son los coeficientes del logaritmo original F.

**Teorema.** En toda esta clase hacen falta al menos cuatro monomios. Para d<p<2d, cuatro bastan y el menor grado es 2dp. Una coordenada que alcanza ambos mínimos es phi(x)=x+t x^(d+1), donde t=−1/(6d) mod p, con soporte de corrección {d,a,a+d,2dp}.

## Residuos y tres cadenas inevitables
En el producto B_k=dk C_(dk), la capa p nunca contribuye negativamente, y el intervalo negativo de la capa p² empieza en k=(p²+1)/d. Por eso a es el primer polo p-unitario y b es el primer polo doble. En grado dp el defecto pC_(dp)−C_d tiene residuo
(r−d+1)/(2r(d/2−1)(d−1)) no nulo; al obtenerlo en un bloque p completo, la razón de factores divididos por p es (r−d/2)/r. Estos tres residuos iniciales sobreviven cada cambio estricto: la parte anterior al grado a de pF solo contiene potencias p-ésimas, y p²F comienza en b. Por Artin–Hasse, la cadena d falla si el defecto de dp no se modifica, la cadena a falla al pasar a pa (la raíz tiene valoración escalada 2), y el término doble b se debe corregir en el propio índice b: su valoración negativa es congruente con 2 módulo p, frente a 1 para w_e^p/p. Las tres cadenas son distintas.

## Una cuarta indispensable, incluso permitiendo mayor grado
Escriba U_0=pC_a, U_1=pC_(a+d), V_0=p²C_b y V_1=p²C_c, todos reducidos módulo p. Se obtienen las razones
    U_1/U_0 = 1/[2(d+1)],
    V_1/V_0 = e/[2(e+d)].
En la primera, el paso de la recurrencia de B multiplica por 1/2 módulo p y dividir por el nuevo grado aporta 1/(d+1). En la segunda, se añade un bloque de p pasos a partir de k=b/d, que es múltiplo de p. Los factores no divisibles por p se cancelan mod p. Los únicos factores divididos por p son e+r en el denominador y e+r−d/2 en el numerador. Como e+r es p+d, vuelven a dar 1/2. Al dividir por grado aparece e/(e+d).

Para usar solamente las tres cadenas inevitables hay que anular todos los residuos dobles en grados b+ps para 1≤s≤d. Son <2D: si p<2d, r>d/2 da p>3d/2 y e+d=3d<2p; si p≥2d, e+d< p+2d≤2p. Sus raíces de cadena son p-unitarias, distintas y en (p,2p). Al sacar la raíz de Frobenius, la anulación sucesiva fuerza los coeficientes de phi en grados 2 a d a ser 0 módulo p, y obliga a t=[x^(d+1)]phi=−1/[2(e+d)] para anular c. Sin embargo, para anular a+d se necesita t=−1/[2(d+1)], pues a≡1 mod p y los términos anteriores a a no aportan a ese índice p-unitario. Son valores distintos: e mod p=d−r≠1 (si fuera 1, p≡−1 mod d daría p²≡1 mod d). Un residuo activo en a+d fuerza otra cadena: la valoración de su raíz es d+2<p, y su sucesor no puede cancelar la contribución negativa. Las desigualdades siguen de r>d/2, d≥10 en esta clase. Concluye el mínimo inferior de cuatro.

## Construcción óptima en d<p<2d
Aquí e=2d. Antes de N, los polos simples que importan están en dp,a,a+d: el segundo múltiplo de dp se sale de N, y ningún grado posterior a a+d de la misma congruencia cabe en N. Antes de M, los polos dobles están en 2dp y 3dp, pues los residuos dobles son potencias p-ésimas en grados múltiplos de d y 4dp>M. El t indicado borra 3dp y no introduce grados nuevos dentro de ninguna de las dos ventanas por simetría. Se restan los coeficientes escalados exactos en a,a+d,2dp; en d se cambia G_d por el entero T congruente con pG_(dp) módulo p. Al dividir por E_p(pi^d T x^d), el logaritmo residual tiene valoración al menos p+1 en cada índice crítico. Los términos nuevos en dp^j, j≥2, tienen valoración ≥dp^j−jD≥p+1. Por encima de M la cola tiene C_n de valoración ≥−2 hasta dp², ≥−3 para dp²≤n<p³ y ≥−2s cuando p^s≤n<p^(s+1), s≥3; de ahí la valoración escalada ≥p+1. Esta última comparación también cubre los sucesores de a y a+d. La sustitución estricta no empeora las cotas porque no disminuye ningún grado; los términos trasladados por encima de M ganan la diferencia de grados en valoración pi-ádica y sus coeficientes originales debajo de M tenían a lo sumo polos dobles. Legendre da integridad a todos los órdenes. El monomio inevitable en b=2dp prueba optimalidad de grado.

Ejemplo d=26,p=47: t=25, cuatro monomios en grados 26, 2210, 2236 y 2444. Antes de optimizar hay cinco cadenas, con polo doble adicional en 3666. No se determina aquí el número mínimo para p≥2d, ni la prioridad bibliográfica.

## Reproducción
    sha256sum -c SHA256SUMS
    python3 comprobar.py | diff -u resultados.json -

El verificador contrasta los residuos por recurrencia modular y, aparte, calcula por convolución racional la exponencial corregida en los ejemplos (10,17) y (26,47). Los barridos solo contrastan la prueba; no la sustituyen.
