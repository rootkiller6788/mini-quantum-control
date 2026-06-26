#include "qgs_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* qgs_alloc(size_t size) {
    void* ptr = calloc(1, size);
    if (!ptr) { fprintf(stderr, "QGS: alloc of %zu bytes failed\n", size); abort(); }
    return ptr;
}
static double qgs_maxd(double a, double b) { return (a > b) ? a : b; }
static int qgs_maxi(int a, int b) { return (a > b) ? a : b; }

/* --- Utilities --- */
QGSComplex qgs_complex_mul(QGSComplex a, QGSComplex b) {
    return (creal(a)*creal(b)-cimag(a)*cimag(b))+(creal(a)*cimag(b)+cimag(a)*creal(b))*I;
}
QGSComplex qgs_complex_add(QGSComplex a, QGSComplex b) { return (creal(a)+creal(b))+(cimag(a)+cimag(b))*I; }
QGSComplex qgs_complex_sub(QGSComplex a, QGSComplex b) { return (creal(a)-creal(b))+(cimag(a)-cimag(b))*I; }
QGSComplex qgs_complex_conj(QGSComplex a) { return creal(a)-cimag(a)*I; }
double qgs_complex_abs(QGSComplex a) { return sqrt(creal(a)*creal(a)+cimag(a)*cimag(a)); }
QGSComplex qgs_complex_exp(QGSComplex a) { double r=exp(creal(a)),im=cimag(a); return r*cos(im)+r*sin(im)*I; }
QGSComplex qgs_complex_from_polar(double r, double theta) { return r*cos(theta)+r*sin(theta)*I; }
int qgs_bit_reverse(int x, int nb) { int r=0; for(int i=0;i<nb;i++){r=(r<<1)|(x&1);x>>=1;} return r; }
int qgs_gray_code(int n) { return n^(n>>1); }
bool qgs_is_power_of_two(int n) { return (n>0)&&((n&(n-1))==0); }
int qgs_log2(int n) { if(n<=0)return -1; int r=0; while(n>>=1)r++; return r; }
double qgs_random_uniform(void) { return (double)rand()/(double)RAND_MAX; }
double qgs_random_gaussian(void) { double u1=qgs_random_uniform(),u2=qgs_random_uniform(); if(u1<1e-15)u1=1e-15; return sqrt(-2.0*log(u1))*cos(2.0*QGS_PI*u2); }

/* --- Matrix Operations --- */
QGSMatrix* qgs_matrix_create(int dim) {
    QGSMatrix* m=(QGSMatrix*)qgs_alloc(sizeof(QGSMatrix));
    m->data=(QGSComplex*)qgs_alloc(dim*dim*sizeof(QGSComplex));
    m->dimension=dim; m->num_qubits=qgs_log2(dim); m->is_unitary=false; return m;
}
QGSMatrix* qgs_matrix_create_identity(int dim) {
    QGSMatrix* m=qgs_matrix_create(dim);
    for(int i=0;i<dim;i++) m->data[i*dim+i]=1.0+0.0*I;
    m->is_unitary=true; return m;
}
void qgs_matrix_free(QGSMatrix* m) { if(!m)return; free(m->data); free(m); }
QGSMatrix* qgs_matrix_clone(const QGSMatrix* m) {
    if(!m)return NULL; QGSMatrix* c=qgs_matrix_create(m->dimension);
    for(int i=0;i<m->dimension*m->dimension;i++)c->data[i]=m->data[i];
    c->num_qubits=m->num_qubits; c->is_unitary=m->is_unitary; return c;
}
void qgs_matrix_set_element(QGSMatrix* m, int r, int c, QGSComplex v) {
    if(!m||r<0||r>=m->dimension||c<0||c>=m->dimension)return;
    m->data[r*m->dimension+c]=v; m->is_unitary=false;
}
QGSComplex qgs_matrix_get_element(const QGSMatrix* m, int r, int c) {
    if(!m||r<0||r>=m->dimension||c<0||c>=m->dimension)return 0.0+0.0*I;
    return m->data[r*m->dimension+c];
}
void qgs_matrix_mul(QGSMatrix* res, const QGSMatrix* a, const QGSMatrix* b) {
    if(!res||!a||!b)return;
    if(a->dimension!=b->dimension||a->dimension!=res->dimension)return;
    int d=a->dimension;
    QGSComplex* tmp=(QGSComplex*)qgs_alloc(d*d*sizeof(QGSComplex));
    for(int i=0;i<d;i++) for(int j=0;j<d;j++) {
        QGSComplex sum=0.0+0.0*I;
        for(int k=0;k<d;k++) sum=qgs_complex_add(sum,qgs_complex_mul(a->data[i*d+k],b->data[k*d+j]));
        tmp[i*d+j]=sum;
    }
    for(int i=0;i<d*d;i++)res->data[i]=tmp[i]; res->is_unitary=false; free(tmp);
}
void qgs_matrix_kron(QGSMatrix* res, const QGSMatrix* a, const QGSMatrix* b) {
    if(!res||!a||!b)return; int da=a->dimension,db=b->dimension,dr=da*db;
    if(res->dimension!=dr)return;
    for(int ia=0;ia<da;ia++)for(int ja=0;ja<da;ja++)for(int ib=0;ib<db;ib++)for(int jb=0;jb<db;jb++)
        res->data[(ia*db+ib)*dr+(ja*db+jb)]=qgs_complex_mul(a->data[ia*da+ja],b->data[ib*db+jb]);
    res->is_unitary=false;
}
void qgs_matrix_adjoint(QGSMatrix* res, const QGSMatrix* m) {
    if(!res||!m||res->dimension!=m->dimension)return; int d=m->dimension;
    for(int i=0;i<d;i++)for(int j=0;j<d;j++)res->data[i*d+j]=qgs_complex_conj(m->data[j*d+i]);
    res->is_unitary=m->is_unitary;
}
QGSComplex qgs_matrix_trace(const QGSMatrix* m) {
    if(!m)return 0.0+0.0*I; QGSComplex tr=0.0+0.0*I;
    for(int i=0;i<m->dimension;i++)tr=qgs_complex_add(tr,m->data[i*m->dimension+i]); return tr;
}
bool qgs_matrix_is_unitary(const QGSMatrix* m, double tol) {
    if(!m)return false; int d=m->dimension;
    for(int i=0;i<d;i++)for(int j=0;j<d;j++) {
        QGSComplex sum=0.0+0.0*I;
        for(int k=0;k<d;k++)sum=qgs_complex_add(sum,qgs_complex_mul(m->data[i*d+k],qgs_complex_conj(m->data[j*d+k])));
        double exp=(i==j)?1.0:0.0;
        if(fabs(creal(sum)-exp)>tol||fabs(cimag(sum))>tol)return false;
    }
    return true;
}
bool qgs_matrix_is_hermitian(const QGSMatrix* m, double tol) {
    if(!m)return false; int d=m->dimension;
    for(int i=0;i<d;i++)for(int j=i;j<d;j++) {
        QGSComplex mij=m->data[i*d+j],mji=m->data[j*d+i];
        if(fabs(creal(mij)-creal(mji))>tol||fabs(cimag(mij)+cimag(mji))>tol)return false;
    }
    return true;
}
double qgs_matrix_frobenius_norm(const QGSMatrix* m) {
    if(!m)return 0.0; double s=0.0;
    for(int i=0;i<m->dimension*m->dimension;i++){double a=qgs_complex_abs(m->data[i]);s+=a*a;}
    return sqrt(s);
}
double qgs_matrix_operator_norm(const QGSMatrix* m) {
    if(!m||m->dimension==0)return 0.0; int d=m->dimension;
    double* v=(double*)qgs_alloc(2*d*sizeof(double));
    double* nxt=(double*)qgs_alloc(2*d*sizeof(double));
    for(int i=0;i<d;i++){v[2*i]=qgs_random_gaussian();v[2*i+1]=qgs_random_gaussian();}
    double nm=0.0;for(int i=0;i<2*d;i++)nm+=v[i]*v[i];nm=sqrt(nm);
    for(int i=0;i<2*d;i++)v[i]/=nm;
    for(int iter=0;iter<20;iter++) {
        for(int i=0;i<d;i++){double re=0,im=0;for(int j=0;j<d;j++){double mr=creal(m->data[i*d+j]),mi=cimag(m->data[i*d+j]);re+=mr*v[2*j]-mi*v[2*j+1];im+=mr*v[2*j+1]+mi*v[2*j];}nxt[2*i]=re;nxt[2*i+1]=im;}
        for(int i=0;i<d;i++){double re=0,im=0;for(int j=0;j<d;j++){double mr=creal(m->data[j*d+i]),mi=-cimag(m->data[j*d+i]);re+=mr*nxt[2*j]-mi*nxt[2*j+1];im+=mr*nxt[2*j+1]+mi*nxt[2*j];}v[2*i]=re;v[2*i+1]=im;}
        nm=0.0;for(int i=0;i<2*d;i++)nm+=v[i]*v[i];nm=sqrt(nm);for(int i=0;i<2*d;i++)v[i]/=nm;
    }
    double rq=0.0;for(int i=0;i<d;i++){double re=0,im=0;for(int j=0;j<d;j++){double mr=creal(m->data[i*d+j]),mi=cimag(m->data[i*d+j]);re+=mr*v[2*j]-mi*v[2*j+1];im+=mr*v[2*j+1]+mi*v[2*j];}rq+=re*re+im*im;}
    free(v);free(nxt);return sqrt(rq);
}
void qgs_matrix_expand(QGSMatrix* res, const QGSMatrix* sm, const QGSQubitSet* qs, int tq) {
    if(!res||!sm||!qs)return; int fdim=1<<tq,sdim=1<<qs->num_qubits;
    if(res->dimension!=fdim||sm->dimension!=sdim)return;
    for(int i=0;i<fdim*fdim;i++)res->data[i]=0.0+0.0*I;
    int am=0;for(int q=0;q<qs->num_qubits;q++)am|=(1<<qs->indices[q]);
    int* bp=(int*)qgs_alloc(qs->num_qubits*sizeof(int));
    for(int q=0;q<qs->num_qubits;q++)bp[q]=qs->indices[q];
    for(int i=0;i<fdim;i++){int ai=0;for(int b=0;b<qs->num_qubits;b++)if(i&(1<<bp[b]))ai|=(1<<b);
        for(int j=0;j<fdim;j++){if((i&~am)!=(j&~am))continue;int aj=0;
            for(int b=0;b<qs->num_qubits;b++)if(j&(1<<bp[b]))aj|=(1<<b);
            res->data[i*fdim+j]=sm->data[ai*sdim+aj];}}
    free(bp);
}
void qgs_matrix_print(const QGSMatrix* m) {
    if(!m){printf("NULL matrix\n");return;}
    printf("Matrix %dx%d:\n",m->dimension,m->dimension);
    for(int i=0;i<m->dimension;i++){for(int j=0;j<m->dimension;j++){QGSComplex v=m->data[i*m->dimension+j];printf("%+.4f%+.4fi  ",creal(v),cimag(v));}printf("\n");}
}

/* --- Fidelity & Distance --- */
double qgs_fidelity_average(const QGSMatrix* U, const QGSMatrix* V) {
    if(!U||!V||U->dimension!=V->dimension)return 0.0; int d=U->dimension; QGSComplex tr=0.0+0.0*I;
    for(int i=0;i<d;i++){QGSComplex sum=0.0+0.0*I;for(int n=0;n<d;n++)sum=qgs_complex_add(sum,qgs_complex_mul(qgs_complex_conj(U->data[n*d+i]),V->data[n*d+i]));tr=qgs_complex_add(tr,sum);}
    double at=creal(tr)*creal(tr)+cimag(tr)*cimag(tr); return (at+(double)d)/(d*(d+1.0));
}
double qgs_fidelity_process(const QGSMatrix* U, const QGSMatrix* V) {
    if(!U||!V||U->dimension!=V->dimension)return 0.0; int d=U->dimension; QGSComplex tr=0.0+0.0*I;
    for(int i=0;i<d;i++)for(int j=0;j<d;j++)tr=qgs_complex_add(tr,qgs_complex_mul(qgs_complex_conj(U->data[j*d+i]),V->data[j*d+i]));
    double at=creal(tr)*creal(tr)+cimag(tr)*cimag(tr); return at/((double)d*(double)d);
}
double qgs_distance_diamond(const QGSMatrix* U, const QGSMatrix* V) { double fp=qgs_fidelity_process(U,V),v=1.0-fp;if(v<0)v=0;return 2.0*sqrt(v); }
double qgs_distance_hilbert_schmidt(const QGSMatrix* U, const QGSMatrix* V) {
    if(!U||!V||U->dimension!=V->dimension)return 0.0; double s=0.0;
    for(int i=0;i<U->dimension*U->dimension;i++){QGSComplex d=qgs_complex_sub(U->data[i],V->data[i]);double a=qgs_complex_abs(d);s+=a*a;}
    return sqrt(s);
}
double qgs_distance_operator(const QGSMatrix* U, const QGSMatrix* V) {
    if(!U||!V||U->dimension!=V->dimension)return 0.0; int d=U->dimension; QGSMatrix* diff=qgs_matrix_create(d);
    for(int i=0;i<d*d;i++)diff->data[i]=qgs_complex_sub(U->data[i],V->data[i]);
    double on=qgs_matrix_operator_norm(diff); qgs_matrix_free(diff); return on;
}
bool qgs_is_equivalent(const QGSMatrix* U, const QGSMatrix* V, double tol) { return U&&V&&U->dimension==V->dimension&&qgs_distance_operator(U,V)<tol; }

/* ============================================================================
 * Gate Creation and Management
 * ============================================================================ */
static void qgs_gate_set_1q(QGSGate* g, QGSComplex m00, QGSComplex m01, QGSComplex m10, QGSComplex m11) {
    g->matrix->data[0]=m00; g->matrix->data[1]=m01; g->matrix->data[2]=m10; g->matrix->data[3]=m11;
    g->matrix->is_unitary=true;
}

QGSGate* qgs_gate_create(QGSGateType type, int nq) {
    QGSGate* g=(QGSGate*)qgs_alloc(sizeof(QGSGate)); g->type=type;
    g->arity=(nq<=1)?QGS_GATE_SINGLE:(nq==2)?QGS_GATE_TWO:(nq==3)?QGS_GATE_THREE:QGS_GATE_MULTI;
    g->matrix=qgs_matrix_create_identity(1<<nq);
    g->qubits.indices=(int*)qgs_alloc(nq*sizeof(int)); g->qubits.num_qubits=nq;
    for(int i=0;i<nq;i++)g->qubits.indices[i]=i;
    g->params=NULL; g->num_params=0; g->name=(char*)qgs_alloc(32);
    strcpy(g->name,qgs_gate_name(type)); return g;
}
void qgs_gate_free(QGSGate* g) { if(!g)return; if(g->matrix)qgs_matrix_free(g->matrix); if(g->qubits.indices)free(g->qubits.indices); if(g->params)free(g->params); if(g->name)free(g->name); free(g); }
QGSGate* qgs_gate_clone(const QGSGate* g) {
    if(!g)return NULL; QGSGate* c=qgs_gate_create(g->type,g->qubits.num_qubits); c->family=g->family;
    for(int i=0;i<g->matrix->dimension*g->matrix->dimension;i++)c->matrix->data[i]=g->matrix->data[i];
    c->matrix->is_unitary=g->matrix->is_unitary;
    for(int i=0;i<g->qubits.num_qubits;i++)c->qubits.indices[i]=g->qubits.indices[i];
    if(g->params&&g->num_params>0){c->num_params=g->num_params; c->params=(double*)qgs_alloc(g->num_params*sizeof(double)); for(int i=0;i<g->num_params;i++)c->params[i]=g->params[i];} return c;
}
const char* qgs_gate_name(QGSGateType t) {
    switch(t){case QGS_GATE_I:return"I";case QGS_GATE_X:return"X";case QGS_GATE_Y:return"Y";case QGS_GATE_Z:return"Z";
    case QGS_GATE_H:return"H";case QGS_GATE_S:return"S";case QGS_GATE_SDG:return"Sdg";case QGS_GATE_T:return"T";case QGS_GATE_TDG:return"Tdg";
    case QGS_GATE_RX:return"Rx";case QGS_GATE_RY:return"Ry";case QGS_GATE_RZ:return"Rz";
    case QGS_GATE_CNOT:return"CNOT";case QGS_GATE_CZ:return"CZ";case QGS_GATE_SWAP:return"SWAP";case QGS_GATE_ISWAP:return"iSWAP";
    case QGS_GATE_TOFFOLI:return"Toffoli";case QGS_GATE_FREDKIN:return"Fredkin";
    case QGS_GATE_U1:return"U1";case QGS_GATE_U2:return"U2";case QGS_GATE_U3:return"U3";case QGS_GATE_CUSTOM:return"Custom";default:return"?";}
}
QGSGate* qgs_gate_I(void){QGSGate*g=qgs_gate_create(QGS_GATE_I,1);g->family=QGS_FAMILY_PAULI;qgs_gate_set_1q(g,1+0*I,0,0,1+0*I);return g;}
QGSGate* qgs_gate_X(void){QGSGate*g=qgs_gate_create(QGS_GATE_X,1);g->family=QGS_FAMILY_PAULI;qgs_gate_set_1q(g,0,1+0*I,1+0*I,0);return g;}
QGSGate* qgs_gate_Y(void){QGSGate*g=qgs_gate_create(QGS_GATE_Y,1);g->family=QGS_FAMILY_PAULI;qgs_gate_set_1q(g,0,0-1*I,0+1*I,0);return g;}
QGSGate* qgs_gate_Z(void){QGSGate*g=qgs_gate_create(QGS_GATE_Z,1);g->family=QGS_FAMILY_PAULI;qgs_gate_set_1q(g,1+0*I,0,0,-1+0*I);return g;}
QGSGate* qgs_gate_H(void){QGSGate*g=qgs_gate_create(QGS_GATE_H,1);g->family=QGS_FAMILY_CLIFFORD;double is2=QGS_INV_SQRT2;qgs_gate_set_1q(g,is2+0*I,is2+0*I,is2+0*I,-is2+0*I);return g;}
QGSGate* qgs_gate_S(void){QGSGate*g=qgs_gate_create(QGS_GATE_S,1);g->family=QGS_FAMILY_PHASE;qgs_gate_set_1q(g,1+0*I,0,0,0+1*I);return g;}
QGSGate* qgs_gate_Sdg(void){QGSGate*g=qgs_gate_create(QGS_GATE_SDG,1);g->family=QGS_FAMILY_PHASE;qgs_gate_set_1q(g,1+0*I,0,0,0-1*I);return g;}
QGSGate* qgs_gate_T(void){QGSGate*g=qgs_gate_create(QGS_GATE_T,1);g->family=QGS_FAMILY_PHASE;QGSComplex t=qgs_complex_exp(QGS_PI_4*I);qgs_gate_set_1q(g,1+0*I,0,0,t);return g;}
QGSGate* qgs_gate_Tdg(void){QGSGate*g=qgs_gate_create(QGS_GATE_TDG,1);g->family=QGS_FAMILY_PHASE;QGSComplex t=qgs_complex_exp(-QGS_PI_4*I);qgs_gate_set_1q(g,1+0*I,0,0,t);return g;}
QGSGate* qgs_gate_RX(double th){QGSGate*g=qgs_gate_create(QGS_GATE_RX,1);g->family=QGS_FAMILY_ROTATION;g->num_params=1;g->params=(double*)qgs_alloc(sizeof(double));g->params[0]=th;double c=cos(th/2),s=sin(th/2);qgs_gate_set_1q(g,c+0*I,0-s*I,0-s*I,c+0*I);return g;}
QGSGate* qgs_gate_RY(double th){QGSGate*g=qgs_gate_create(QGS_GATE_RY,1);g->family=QGS_FAMILY_ROTATION;g->num_params=1;g->params=(double*)qgs_alloc(sizeof(double));g->params[0]=th;double c=cos(th/2),s=sin(th/2);qgs_gate_set_1q(g,c+0*I,-s+0*I,s+0*I,c+0*I);return g;}
QGSGate* qgs_gate_RZ(double th){QGSGate*g=qgs_gate_create(QGS_GATE_RZ,1);g->family=QGS_FAMILY_ROTATION;g->num_params=1;g->params=(double*)qgs_alloc(sizeof(double));g->params[0]=th;QGSComplex e1=qgs_complex_exp(-th/2*I),e2=qgs_complex_exp(th/2*I);qgs_gate_set_1q(g,e1,0,0,e2);return g;}
QGSGate* qgs_gate_U1(double la){QGSGate*g=qgs_gate_create(QGS_GATE_U1,1);g->family=QGS_FAMILY_PHASE;g->num_params=1;g->params=(double*)qgs_alloc(sizeof(double));g->params[0]=la;QGSComplex e=qgs_complex_exp(la*I);qgs_gate_set_1q(g,1+0*I,0,0,e);return g;}
QGSGate* qgs_gate_U2(double ph,double la){QGSGate*g=qgs_gate_create(QGS_GATE_U2,1);g->family=QGS_FAMILY_ROTATION;g->num_params=2;g->params=(double*)qgs_alloc(2*sizeof(double));g->params[0]=ph;g->params[1]=la;double is2=QGS_INV_SQRT2;QGSComplex e1=-qgs_complex_exp(la*I),e2=qgs_complex_exp(ph*I),e3=qgs_complex_exp((ph+la)*I);qgs_gate_set_1q(g,is2+0*I,is2*e1,is2*e2,is2*e3);return g;}
QGSGate* qgs_gate_U3(double th,double ph,double la){QGSGate*g=qgs_gate_create(QGS_GATE_U3,1);g->family=QGS_FAMILY_ROTATION;g->num_params=3;g->params=(double*)qgs_alloc(3*sizeof(double));g->params[0]=th;g->params[1]=ph;g->params[2]=la;double c=cos(th/2),s=sin(th/2);QGSComplex e1=-qgs_complex_exp(la*I),e2=qgs_complex_exp(ph*I),e3=qgs_complex_exp((ph+la)*I);qgs_gate_set_1q(g,c+0*I,-s*e1,s*e2,c*e3);return g;}

QGSGate* qgs_gate_CNOT(void){QGSGate*g=qgs_gate_create(QGS_GATE_CNOT,2);g->family=QGS_FAMILY_CONTROLLED;g->qubits.indices[0]=0;g->qubits.indices[1]=1;int d=4;for(int i=0;i<d*d;i++)g->matrix->data[i]=0;g->matrix->data[0*d+0]=1+0*I;g->matrix->data[1*d+1]=1+0*I;g->matrix->data[2*d+3]=1+0*I;g->matrix->data[3*d+2]=1+0*I;g->matrix->is_unitary=true;return g;}
QGSGate* qgs_gate_CZ(void){QGSGate*g=qgs_gate_create(QGS_GATE_CZ,2);g->family=QGS_FAMILY_CONTROLLED;int d=4;for(int i=0;i<d*d;i++)g->matrix->data[i]=0;for(int i=0;i<3;i++)g->matrix->data[i*d+i]=1+0*I;g->matrix->data[3*d+3]=-1+0*I;g->matrix->is_unitary=true;return g;}
QGSGate* qgs_gate_SWAP(void){QGSGate*g=qgs_gate_create(QGS_GATE_SWAP,2);g->family=QGS_FAMILY_SWAP;int d=4;for(int i=0;i<d*d;i++)g->matrix->data[i]=0;g->matrix->data[0]=1+0*I;g->matrix->data[1*d+2]=1+0*I;g->matrix->data[2*d+1]=1+0*I;g->matrix->data[3*d+3]=1+0*I;g->matrix->is_unitary=true;return g;}
QGSGate* qgs_gate_iSWAP(void){QGSGate*g=qgs_gate_create(QGS_GATE_ISWAP,2);g->family=QGS_FAMILY_SWAP;int d=4;for(int i=0;i<d*d;i++)g->matrix->data[i]=0;g->matrix->data[0]=1+0*I;g->matrix->data[1*d+2]=0+1*I;g->matrix->data[2*d+1]=0+1*I;g->matrix->data[3*d+3]=1+0*I;g->matrix->is_unitary=true;return g;}
QGSGate* qgs_gate_controlled(const QGSGate* base){if(!base)return NULL;int nq=base->qubits.num_qubits+1;QGSGate*g=qgs_gate_create(QGS_GATE_CUSTOM,nq);g->family=QGS_FAMILY_CONTROLLED;int bd=base->matrix->dimension,d=bd*2;for(int i=0;i<d*d;i++)g->matrix->data[i]=0;for(int i=0;i<bd;i++)g->matrix->data[i*d+i]=1+0*I;for(int i=0;i<bd;i++)for(int j=0;j<bd;j++)g->matrix->data[(bd+i)*d+(bd+j)]=base->matrix->data[i*bd+j];g->matrix->is_unitary=true;return g;}
QGSGate* qgs_gate_Toffoli(void){QGSGate*g=qgs_gate_create(QGS_GATE_TOFFOLI,3);g->family=QGS_FAMILY_CONTROLLED;g->qubits.indices[0]=0;g->qubits.indices[1]=1;g->qubits.indices[2]=2;int d=8;for(int i=0;i<d*d;i++)g->matrix->data[i]=0;for(int i=0;i<6;i++)g->matrix->data[i*d+i]=1+0*I;g->matrix->data[6*d+7]=1+0*I;g->matrix->data[7*d+6]=1+0*I;g->matrix->is_unitary=true;return g;}
QGSGate* qgs_gate_Fredkin(void){QGSGate*g=qgs_gate_create(QGS_GATE_FREDKIN,3);g->family=QGS_FAMILY_SWAP;int d=8;for(int i=0;i<d*d;i++)g->matrix->data[i]=0;for(int i=0;i<8;i++){if(i==5)g->matrix->data[5*d+6]=1+0*I;else if(i==6)g->matrix->data[6*d+5]=1+0*I;else g->matrix->data[i*d+i]=1+0*I;}g->matrix->is_unitary=true;return g;}
QGSGate* qgs_gate_custom(const QGSMatrix* m){if(!m)return NULL;QGSGate*g=qgs_gate_create(QGS_GATE_CUSTOM,m->num_qubits);g->family=QGS_FAMILY_SPECIAL;qgs_matrix_free(g->matrix);g->matrix=qgs_matrix_clone(m);return g;}

QGSGateArity qgs_gate_arity(QGSGateType t){switch(t){case QGS_GATE_I:case QGS_GATE_X:case QGS_GATE_Y:case QGS_GATE_Z:case QGS_GATE_H:case QGS_GATE_S:case QGS_GATE_SDG:case QGS_GATE_T:case QGS_GATE_TDG:case QGS_GATE_RX:case QGS_GATE_RY:case QGS_GATE_RZ:case QGS_GATE_U1:case QGS_GATE_U2:case QGS_GATE_U3:return QGS_GATE_SINGLE;case QGS_GATE_CNOT:case QGS_GATE_CZ:case QGS_GATE_SWAP:case QGS_GATE_ISWAP:return QGS_GATE_TWO;case QGS_GATE_TOFFOLI:case QGS_GATE_FREDKIN:return QGS_GATE_THREE;default:return QGS_GATE_MULTI;}}
double qgs_gate_cost(const QGSGate* g, QGSCostMetric m){if(!g)return 0.0;switch(m){case QGS_COST_GATE_COUNT:return 1.0;case QGS_COST_T_COUNT:return(g->type==QGS_GATE_T||g->type==QGS_GATE_TDG)?1.0:0.0;case QGS_COST_T_DEPTH:return(g->type==QGS_GATE_T||g->type==QGS_GATE_TDG)?1.0:0.0;case QGS_COST_CNOT_COUNT:return(g->arity>=QGS_GATE_TWO)?1.0:0.0;case QGS_COST_CIRC_DEPTH:return 1.0;case QGS_COST_COMPOSITE:if(g->arity==QGS_GATE_SINGLE)return 1.0;if(g->arity==QGS_GATE_TWO)return 10.0;if(g->arity==QGS_GATE_THREE)return 50.0;return 100.0;default:return 1.0;}}
bool qgs_gate_is_clifford(const QGSGate* g){if(!g)return false;if(g->family==QGS_FAMILY_PAULI||g->family==QGS_FAMILY_CLIFFORD)return true;switch(g->type){case QGS_GATE_S:case QGS_GATE_SDG:case QGS_GATE_CNOT:case QGS_GATE_CZ:case QGS_GATE_SWAP:case QGS_GATE_I:return true;default:return false;}}
bool qgs_gate_is_pauli(const QGSGate* g){return g&&g->family==QGS_FAMILY_PAULI;}
void qgs_gate_print(const QGSGate* g){if(!g)return;printf("Gate:%s [%d] q=",g->name,g->qubits.num_qubits);for(int i=0;i<g->qubits.num_qubits;i++)printf("%d%s",g->qubits.indices[i],i<g->qubits.num_qubits-1?",":"");if(g->num_params>0){printf(" p=");for(int i=0;i<g->num_params;i++)printf("%.4f%s",g->params[i],i<g->num_params-1?",":"");}printf("\n");}

/* --- Circuit Operations --- */
QGSCircuit* qgs_circuit_create(int nq, int cap){QGSCircuit*c=(QGSCircuit*)qgs_alloc(sizeof(QGSCircuit));c->num_qubits=nq;c->capacity=(cap>0)?cap:64;c->gates=(QGSGate**)qgs_alloc(c->capacity*sizeof(QGSGate*));c->num_gates=0;c->cost_metric=QGS_COST_GATE_COUNT;return c;}
void qgs_circuit_free(QGSCircuit* c){if(!c)return;for(int i=0;i<c->num_gates;i++)qgs_gate_free(c->gates[i]);free(c->gates);free(c);}
void qgs_circuit_append(QGSCircuit* c, const QGSGate* g){if(!c||!g)return;if(c->num_gates>=c->capacity){c->capacity*=2;c->gates=(QGSGate**)realloc(c->gates,c->capacity*sizeof(QGSGate*));}c->gates[c->num_gates]=qgs_gate_clone(g);c->num_gates++;}
void qgs_circuit_insert(QGSCircuit* c, int pos, const QGSGate* g){if(!c||!g||pos<0||pos>c->num_gates)return;if(c->num_gates>=c->capacity){c->capacity*=2;c->gates=(QGSGate**)realloc(c->gates,c->capacity*sizeof(QGSGate*));}for(int i=c->num_gates;i>pos;i--)c->gates[i]=c->gates[i-1];c->gates[pos]=qgs_gate_clone(g);c->num_gates++;}
void qgs_circuit_remove(QGSCircuit* c, int pos){if(!c||pos<0||pos>=c->num_gates)return;qgs_gate_free(c->gates[pos]);for(int i=pos;i<c->num_gates-1;i++)c->gates[i]=c->gates[i+1];c->num_gates--;}
QGSCircuit* qgs_circuit_clone(const QGSCircuit* c){if(!c)return NULL;QGSCircuit* cl=qgs_circuit_create(c->num_qubits,c->capacity);for(int i=0;i<c->num_gates;i++)qgs_circuit_append(cl,c->gates[i]);cl->cost_metric=c->cost_metric;return cl;}
QGSCircuit* qgs_circuit_concat(const QGSCircuit* a, const QGSCircuit* b){if(!a&&!b)return NULL;if(!a)return qgs_circuit_clone(b);if(!b)return qgs_circuit_clone(a);int nq=(a->num_qubits>b->num_qubits)?a->num_qubits:b->num_qubits;QGSCircuit* r=qgs_circuit_create(nq,a->num_gates+b->num_gates+16);for(int i=0;i<a->num_gates;i++)qgs_circuit_append(r,a->gates[i]);for(int i=0;i<b->num_gates;i++)qgs_circuit_append(r,b->gates[i]);return r;}
QGSCircuit* qgs_circuit_inverse(const QGSCircuit* c){if(!c)return NULL;QGSCircuit* inv=qgs_circuit_create(c->num_qubits,c->num_gates);for(int i=c->num_gates-1;i>=0;i--){QGSGate* g=qgs_gate_clone(c->gates[i]);qgs_matrix_adjoint(g->matrix,g->matrix);inv->gates[inv->num_gates]=g;inv->num_gates++;}return inv;}
QGSMatrix* qgs_circuit_unitary(const QGSCircuit* c){if(!c||c->num_qubits<=0)return NULL;int d=1<<c->num_qubits;QGSMatrix* U=qgs_matrix_create_identity(d);QGSMatrix* tmp=qgs_matrix_create(d);for(int g=0;g<c->num_gates;g++){QGSGate* gate=c->gates[g];QGSMatrix* exp=qgs_matrix_create(d);qgs_matrix_expand(exp,gate->matrix,&gate->qubits,c->num_qubits);qgs_matrix_mul(tmp,U,exp);for(int i=0;i<d*d;i++)U->data[i]=tmp->data[i];qgs_matrix_free(exp);}qgs_matrix_free(tmp);U->is_unitary=true;return U;}
void qgs_circuit_cost(const QGSCircuit* c, QGSGateCost* cost){if(!c||!cost)return;memset(cost,0,sizeof(QGSGateCost));cost->gate_count=c->num_gates;for(int i=0;i<c->num_gates;i++){QGSGate* g=c->gates[i];if(g->type==QGS_GATE_T||g->type==QGS_GATE_TDG)cost->t_count++;if(g->arity>=QGS_GATE_TWO)cost->cnot_count++;if(g->arity==QGS_GATE_SINGLE)cost->single_count++;}cost->t_depth=cost->t_count;cost->circuit_depth=c->num_gates;cost->composite_cost=cost->single_count+10.0*cost->cnot_count+50.0*cost->t_count;}
void qgs_circuit_print(const QGSCircuit* c){if(!c)return;printf("Circuit: %d qubits, %d gates\n",c->num_qubits,c->num_gates);for(int i=0;i<c->num_gates;i++){printf("  [%3d] ",i);qgs_gate_print(c->gates[i]);}}

/* --- Gate Set Management --- */
QGSGateSet* qgs_gateset_create(QGSLibrary lib){QGSGateSet* gs=(QGSGateSet*)qgs_alloc(sizeof(QGSGateSet));gs->library=lib;gs->gates=NULL;gs->num_gates=0;gs->is_universal=false;gs->max_arity=0;switch(lib){case QGS_LIB_CLIFFORD:gs->gates=(QGSGate**)qgs_alloc(8*sizeof(QGSGate*));gs->num_gates=8;gs->max_arity=2;gs->gates[0]=qgs_gate_I();gs->gates[1]=qgs_gate_X();gs->gates[2]=qgs_gate_Y();gs->gates[3]=qgs_gate_Z();gs->gates[4]=qgs_gate_H();gs->gates[5]=qgs_gate_S();gs->gates[6]=qgs_gate_Sdg();gs->gates[7]=qgs_gate_CNOT();break;case QGS_LIB_CLIFFORD_T:gs->gates=(QGSGate**)qgs_alloc(10*sizeof(QGSGate*));gs->num_gates=10;gs->max_arity=2;gs->is_universal=true;gs->gates[0]=qgs_gate_I();gs->gates[1]=qgs_gate_X();gs->gates[2]=qgs_gate_Y();gs->gates[3]=qgs_gate_Z();gs->gates[4]=qgs_gate_H();gs->gates[5]=qgs_gate_S();gs->gates[6]=qgs_gate_Sdg();gs->gates[7]=qgs_gate_T();gs->gates[8]=qgs_gate_Tdg();gs->gates[9]=qgs_gate_CNOT();break;default:gs->gates=(QGSGate**)qgs_alloc(4*sizeof(QGSGate*));gs->num_gates=0;break;}return gs;}
void qgs_gateset_free(QGSGateSet* gs){if(!gs)return;for(int i=0;i<gs->num_gates;i++)qgs_gate_free(gs->gates[i]);free(gs->gates);free(gs);}
void qgs_gateset_add_gate(QGSGateSet* gs, const QGSGate* g){if(!gs||!g)return;gs->gates=(QGSGate**)realloc(gs->gates,(gs->num_gates+1)*sizeof(QGSGate*));gs->gates[gs->num_gates]=qgs_gate_clone(g);gs->num_gates++;if(g->qubits.num_qubits>gs->max_arity)gs->max_arity=g->qubits.num_qubits;}
bool qgs_gateset_contains(const QGSGateSet* gs, QGSGateType t){if(!gs)return false;for(int i=0;i<gs->num_gates;i++)if(gs->gates[i]->type==t)return true;return false;}
bool qgs_gateset_is_universal(const QGSGateSet* gs){if(!gs)return false;if(gs->is_universal)return true;bool hh=qgs_gateset_contains(gs,QGS_GATE_H),tt=qgs_gateset_contains(gs,QGS_GATE_T),cc=qgs_gateset_contains(gs,QGS_GATE_CNOT);if(hh&&tt&&cc)return true;if(hh&&tt&&qgs_gateset_contains(gs,QGS_GATE_TOFFOLI))return true;return false;}
int qgs_gateset_rank(const QGSGateSet* gs){return gs?gs->num_gates:0;}
void qgs_gateset_print(const QGSGateSet* gs){if(!gs)return;printf("GateSet: lib=%d %d gates universal=%s\n",(int)gs->library,gs->num_gates,gs->is_universal?"yes":"no");for(int i=0;i<gs->num_gates;i++)printf("  [%d] %s\n",i,gs->gates[i]->name);}

/* --- Synthesis Config & Results --- */
QGSSynthesisConfig* qgs_config_create(void){QGSSynthesisConfig*c=(QGSSynthesisConfig*)qgs_alloc(sizeof(QGSSynthesisConfig));qgs_config_set_defaults(c);return c;}
void qgs_config_free(QGSSynthesisConfig* c){free(c);}
void qgs_config_set_defaults(QGSSynthesisConfig* c){if(!c)return;c->library=QGS_LIB_CLIFFORD_T;c->method=QGS_METHOD_QSD;c->cost_metric=QGS_COST_CNOT_COUNT;c->epsilon=1e-6;c->max_depth=1000000;c->max_gates=1000000;c->ancilla_allowed=true;c->optimize_t_count=false;c->topology_aware=false;memset(c->connectivity_graph,0,sizeof(c->connectivity_graph));c->num_physical_qubits=0;}
void qgs_config_print(const QGSSynthesisConfig* c){if(!c)return;printf("SynthesisConfig: lib=%d method=%d cost=%d eps=%g max_gates=%d ancilla=%s\n",(int)c->library,(int)c->method,(int)c->cost_metric,c->epsilon,c->max_gates,c->ancilla_allowed?"yes":"no");}
QGSSynthesisResult* qgs_result_create(void){QGSSynthesisResult* r=(QGSSynthesisResult*)qgs_alloc(sizeof(QGSSynthesisResult));r->circuit=NULL;r->target=NULL;r->actual=NULL;r->fidelity=0.0;r->error_bound=0.0;r->achieved_error=0.0;r->method=QGS_METHOD_QSD;r->iterations=0;r->exact=false;return r;}
void qgs_result_free(QGSSynthesisResult* r){if(!r)return;if(r->circuit)qgs_circuit_free(r->circuit);if(r->target)qgs_matrix_free(r->target);if(r->actual)qgs_matrix_free(r->actual);free(r);}
void qgs_result_print(const QGSSynthesisResult* r){if(!r)return;printf("=== Synth Result ===\nMethod=%d Exact=%s Iter=%d\nFidelity=%.10f ErrBound=%.2e Achieved=%.2e\n",(int)r->method,r->exact?"yes":"no",r->iterations,r->fidelity,r->error_bound,r->achieved_error);if(r->circuit)printf("Circuit: %d qubits %d gates\n",r->circuit->num_qubits,r->circuit->num_gates);}
bool qgs_result_meets_threshold(const QGSSynthesisResult* r, double eps){return r&&r->fidelity>=(1.0-eps);}
