/*
 * Coefficients of the regular scalar-relativistic radial equation at fixed V.
 * Independent diagnostic. Indices are orders in delta = E-E_nu. All products
 * and divisions are power-series operations truncated after the requested order.
 */
#include <math.h>
#include <stdint.h>

enum { width = 33 };
typedef struct { long double u[width], w[width]; } series;

static inline void field(int n, long double L, long double nu, long double cr,
                         long double eta, long double h1, const series *a, series *da) {
    long double prev_q = 0.0L, prev_u = 0.0L, prev_w = 0.0L;
    const long double h = cr + eta;
    for (int j=0; j<=n; ++j) {
        const long double u = a->u[j], w = a->w[j];
        const long double q = (u-h1*prev_q)/h;
        da->u[j] = (1.0L-nu)*u + h*w + h1*prev_w;
        da->w[j] = L*q - eta*u - h1*prev_u - (1.0L+nu)*w;
        prev_u=u; prev_w=w; prev_q=q;
    }
}

static inline void displace(int n, const series *a, const series *da, long double dt, series *b) {
    for (int j=0; j<=n; ++j) {
        b->u[j]=a->u[j]+dt*da->u[j];
        b->w[j]=a->w[j]+dt*da->w[j];
    }
}

int expand(int n, int nr, int l, double c, double z, double E,
           const int32_t *stops, const double *step, const double *radius,
           const double *v, const double *dr, double *rho, double *norm) {
    if (n<0 || n>=width || nr<3 || l<0 || z<=0.0 || c<=2*z) return -1;
    const long double L=l*(l+1), h0=2.0L*z/c, nu=sqrtl(1.0L+L-h0*h0);
    series a={0}, b, k1, k2, k3, k4;
    a.u[0]=1.0L; a.w[0]=(nu-1.0L)/h0;
    long double N[width]={0.0L};
    long double D[nr][width];
    for (int j=0; j<=n; ++j) D[0][j]=0;
    int i=0;
    for (int m=1; m<nr; ++m) {
        while (i<stops[m-1]) {
            const long double dt=step[i];
            const int k=2*i;
            long double t[3],p[3],e[3];
            for (int j=0; j<3; ++j) {
                t[j]=(long double)c*radius[k+j];
                p[j]=(long double)radius[k+j]/c;
                e[j]=h0+((long double)E-v[k+j])*p[j];
                if (!(t[j]+e[j]>0.0L)) return -2;
            }
            field(n,L,nu,t[0],e[0],p[0],&a,&k1);
            displace(n,&a,&k1,dt/2.0L,&b);
            field(n,L,nu,t[1],e[1],p[1],&b,&k2);
            displace(n,&a,&k2,dt/2.0L,&b);
            field(n,L,nu,t[1],e[1],p[1],&b,&k3);
            displace(n,&a,&k3,dt,&b);
            field(n,L,nu,t[2],e[2],p[2],&b,&k4);
            for (int j=0; j<=n; ++j) {
                a.u[j]+=dt*(k1.u[j]+2.0L*(k2.u[j]+k3.u[j])+k4.u[j])/6.0L;
                a.w[j]+=dt*(k1.w[j]+2.0L*(k2.w[j]+k3.w[j])+k4.w[j])/6.0L;
            }
            ++i;
        }
        /* The complete energy-dependent metric gives u^2+w^2+L*(u/h)^2. */
        const long double r=radius[2*i], f=powl(r,2.0L*nu), h1=r/c;
        const long double h=c*r+h0+((long double)E-v[2*i])*h1;
        long double q[width];
        for (int j=0; j<=n; ++j) {
            q[j]=(a.u[j]-(j?h1*q[j-1]:0.0L))/h;
            long double d=0.0L;
            for (int k=0; k<=j; ++k) {
                d+=a.u[k]*a.u[j-k]+a.w[k]*a.w[j-k]+L*q[k]*q[j-k];
            }
            D[m][j]=f*d;
            N[j]+=D[m][j]*dr[m];
        }
    }
    if (!(N[0]>0.0L)) return -3;
    for (int j=0; j<=n; ++j) {
        norm[j]=(double)(N[j]/N[0]);
        for (int m=0; m<nr; ++m) {
            long double d=D[m][j];
            for (int k=1; k<=j; ++k) d-=N[k]*D[m][j-k];
            D[m][j]=d/N[0];
            rho[j*nr+m]=(double)D[m][j];
        }
    }
    return 0;
}
