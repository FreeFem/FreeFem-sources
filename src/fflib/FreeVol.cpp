/****************************************************************************/
/* This file is part of FreeFEM.                                            */
/*                                                                          */
/* FreeFEM is free software: you can redistribute it and/or modify          */
/* it under the terms of the GNU Lesser General Public License as           */
/* published by the Free Software Foundation, either version 3 of           */
/* the License, or (at your option) any later version.                      */
/*                                                                          */
/* FreeFEM is distributed in the hope that it will be useful,               */
/* but WITHOUT ANY WARRANTY; without even the implied warranty of           */
/* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the            */
/* GNU Lesser General Public License for more details.                      */
/*                                                                          */
/* You should have received a copy of the GNU Lesser General Public License */
/* along with FreeFEM. If not, see <http://www.gnu.org/licenses/>.          */
/****************************************************************************/
// Under Linux (with FreeFEM++), compile FreeVol.cpp into a plugin with
// ff-c++ -shared -fPIC FreeVol.cpp -I$FREEFEMPP_DIR/include -L$FREEFEMPP_DIR/lib -DFREEVOL_EXPORTS
// or simply ff-c++ -shared -fPIC FreeVol.cpp -DFREEVOL_EXPORTS
// Check that FREEFEMPP_DIR is correctly set (path to the FreeFEM++ installation).
// Make sure the plugins are in the LD_LIBRARY_PATH:
// export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/path/to/plugins
// export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:.

// SUMMARY : ...
// LICENSE : LGPLv3
// ORG     : LJLL Universite Pierre et Marie Curie, Paris, FRANCE
// AUTHORS : ...
// E-MAIL  : ...
//////////////////////////////////////////////////////////////////////
// main file FreeVol to handle finite volume schemes within FreeFem++
/////////////////////////////////////////////////////////////////////

// *INDENT-OFF* //
//ff-c++-LIBRARY-dep:
//ff-c++-cpp-dep:
// *INDENT-ON* //

#include "FreeVol.hpp"
#include <functional>

typedef const Fem2D::Mesh *pMesh;
typedef double R;

// ============================================================================
// ======================== CLASS LeastSq2 ==========================
// ============================================================================
class LeastSq2 {
public:
    R2 l1x,l1y;
    R w2[3];
    int order;
};

void ComputeCoefs (const Mesh &Th,KN<LeastSq2> &geom,long order)
{
    // order : 1 => order 1
    // order : 2 => order 2
    // order : 3= 1|3 => order 1 if one point on boundary, order 2 other
    R d1, d2, d3;
    R w1, w2, w3, sum;
    R2 GH(1./3.,1/3.);
    R2 Pi[3];
    R w[3],di[3];
    int no1=0,no2=0,no3=0;
    //  search vexter on true boundaty
    KN<int> vb(Th.nv,0);
    for (long k=0; k<Th.nt; k++)
    for(int e=0;e<3;++e)
    {
        // search of the edge on the bdy
        int ee=e;long ke=Th.ElementAdj(k,ee);
        if(ke==k || ke<0) {//
            vb[Th(k,(e+1)%3)]=1;
            vb[Th(k,(e+2)%3)]=1;
        }
    }
    for (long k=0; k<Th.nt; k++)
    {
        const Triangle &K = Th[k];
        R2  G=K(GH);
        int edgeonbdy=0;
        R sum=0;
        int nvonb =0;
        for(int e=0;e<3;++e)
        {
            nvonb+= vb[Th(k,e)];
            // search of the edge on the bdy
            int ee=e;long ke=Th.ElementAdj(k,ee);
            if(ke==k || ke<0)
            {
                edgeonbdy++;
                w[e]=0;
                di[e]=0;
            }
            else {
                const Triangle &Ke=Th[ke];// adjacent triangle ...
                Pi[e]=Ke(GH)-G;
                di[e] = 1./Pi[e].norme();
                sum += di[e];
            }
        }
        bool oo2 = (order==2) || ((order>2) &&!nvonb);
        if(edgeonbdy>=2  || abs(sum) < 1e-30){no3++;oo2=2;} // So-so .... See G. Sadaka ...
        if(oo2)
        { // order 2
            no2++;
            R2  P1= K[0]-G, P2=K[1]-G, P3= K[2]-G;
            d1 = P1.norme();
            d2 = P2.norme();
            d3 = P3.norme();
            sum = 1.0/d1 + 1.0/d2 + 1.0/d3;
            w1 = 1.0/(d1*sum);
            w2 = 1.0/(d2*sum);
            w3 = 1.0/(d3*sum);
            R l11 = w1*P1.x*w1*P1.x + w2*P2.x*w2*P2.x + w3*P3.x*w3*P3.x;
            R l12 = w1*P1.x*w1*P1.y + w2*P2.x*w2*P2.y + w3*P3.x*w3*P3.y;
            R l21 = l12;
            R  l22 = w1*P1.y*w1*P1.y + w2*P2.y*w2*P2.y + w3*P3.y*w3*P3.y;
            R det = l11*l22 - l12*l21;
            geom[k].w2[0] = w1*w1;
            geom[k].w2[1] = w2*w2;
            geom[k].w2[2] = w3*w3;
            geom[k].l1x =R2(l22/det,-l12/det);
            geom[k].l1y =R2(-l21/det,l11/det);
            geom[k].order = 2;
        }
        else
        {// order 1
            no1 ++;
            assert(edgeonbdy<2 &&sum > 1e-30);
            w[0] = di[0]/sum;
            w[1] = di[1]/sum;
            w[2] = di[2]/sum;
            if(verbosity>99 &&!mpirank)
                cout << k << " **" << sum << " " << di[0] << " " << di[1] << " " << di[2]
                << " :: " << Pi[0] << " " << Pi[1]<< " " << Pi[2] << " // "
                << w[0] << " " << w[1] << " " << w[2]<< endl;
            
            // K : X_1 is the coordinate of the 3 vertex of the triangle k
            
            R2  WP[3]={ w[0]*Pi[0], w[1]*Pi[1], w[2]*Pi[2]};
            // f = u_ke - u_k
            // L = w .*Pi => L1 = L.x , L2 = L.y,  L 2x3
            //  F = w.*f
            //  L g = F => L'L = LF  ; LF = Pi .*w^2 f
            
            R l11 = WP[0].x*WP[0].x + WP[1].x*WP[1].x + WP[2].x*WP[2].x;
            R l12 = WP[0].x*WP[0].y + WP[1].x*WP[1].y + WP[2].x*WP[2].y;
            R l22 = WP[0].y*WP[0].y + WP[1].y*WP[1].y + WP[2].y*WP[2].y;
            
            R det = l11*l22 - l12*l12;
            geom[k].w2[0] = w[0]*w[0];
            geom[k].w2[1] = w[1]*w[1];
            geom[k].w2[2] = w[2]*w[2];
            geom[k].l1x =R2(l22/det,-l12/det);
            geom[k].l1y =R2(-l12/det,l11/det);
            geom[k].order = 1;
            if(verbosity>99 &&!mpirank)
                cout << k << " : "<<det << " "<< geom[k].l1x <<" ; "<< geom[k].l1y << " : " << geom[k].w2[0] << " " << geom[k].w2[1] << " "<< geom[k].w2[2] <<endl;
        }
    }
    if(verbosity>5&&!mpirank) cout << "ComputeCoefs:: nb Triangle order1 :"<< no1 << " , order2 : "<< no2 << endl;
    if(verbosity &&no3 )
        cout <<" on mpirank: " << mpirank << " ComputeCoefs:: WARNING put order 2:  due to 2 edges on boundary !!! number of cases: " << no3 << endl;
}
// ============================================================================
// ================== UTILITY FUNCTIONS ===========================
// ============================================================================
MatriceMorse<R> *MatVFM01 (const Mesh *pTh, const KN<long> *pvper = 0 )
{
    // U0   input P0
    // u1 sortie P1
    //  u1 = A *u0
    // periodic (pvper: the representative of the periodic class of each vertex): the triangles around all the
    // vertices of the class of the vertex, translated next to it
    ffassert(pTh);
    const Mesh &Th=*pTh;
    const bool per = pvper && pvper->N() == Th.nv;
    MatriceMorse<R> &A = *new MatriceMorse<R>(Th.nv,Th.nt,0,0);
    vector<vector<int> > lst(Th.nv), lsv(Th.nv);// the triangles around the class, and their vertex in the class
    vector<vector<double> > w(Th.nv);
    for(long k=0; k<Th.nt; ++k)
        for(int j=0;j<3;++j) {
            long v = Th(k,j), r = per ? (*pvper)[v] : v;
            lst[r].push_back(k);
            lsv[r].push_back(v);
        }
    R2 barycenter;
    static const double EPS = 1.e-10;
    int degr;
    R ww;
    R Ixx, Iyy, Ixy, ri2;
    R lambda, mu;
    double *sumW=new double[Th.nv];
    R2 GH(1./3.,1/3.);
    for (long i=0; i<Th.nv; ++i) {
        const long ri = per ? (*pvper)[i] : i;
        const vector<int> &lk = lst[ri], &lv = lsv[ri];
        degr=lk.size();
        R dg = degr;
        w[i].resize(degr);
        R2 V=Th(i);
        
        // lagrangian multipliers computation
        Ixx = Ixy = Iyy = 0.0;
        R2 RR=R(-dg)*V;
        // cout << " RR =" <<RR << " " << V << " " << R(-degr) << " " << dg << endl;
        for(int l=0;l<degr;++l){
            long k= lk[l];
            R2 G = Th[k](GH) + (V - (R2)Th(lv[l])),GV(V,G);// translated next to the vertex i (periodic)
            
            ri2 = (GV,GV);
            // cout << "ri2=" << ri2 << endl;
            RR += G;
            
            Ixx += GV.x*GV.x/ri2;
            Ixy += GV.x*GV.y/ri2;
            Iyy += GV.y*GV.y/ri2;
        }
        lambda = (RR.y*Ixy - RR.x*Iyy + EPS)/(Ixx*Iyy - Ixy*Ixy + EPS);
        mu = (RR.x*Ixy - RR.y*Ixx + EPS)/(Ixx*Iyy - Ixy*Ixy + EPS);
        // now we compute the weights
        sumW[i] = 0.0;
        for (int l=0; l<degr; l++) {
            long k= lk[l];
            R2 G = Th[k](GH) + (V - (R2)Th(lv[l])),GV(V,G);
            
            ri2 = (GV,GV);
            ww = fabs (1.0 + (lambda*(GV.x)+mu*(GV.y))/ri2);
            sumW[i] += ww;
            w[i][l]=ww;
        }
        for (int l=0; l<degr; l++) {
            long k= lk[l];
            w[i][l] /= sumW[i];
            A(i,k) += w[i][l] ;// += : a triangle with 2 vertices of the class (periodic)
        }
    }
    delete [] sumW;
    return  &A;
}
MatriceMorse<R> *Matgrads (const Mesh *pTh,long order, const KN<long> *pvper = 0 )
{
    // periodic (pvper): the vertices of a periodic class are the same vertex (the neighbours on the other side)
    ffassert(pTh);
    const Mesh &Th=*pTh;
    const bool per = pvper && pvper->N() == Th.nv;
#define FREEVOL_REPV(v) (per ? (*pvper)[v] : (v))
    R2 GH(1./3.,1/3.);
    long nt = Th.nt,nv=Th.nv;
    MatriceMorse<R> &A = *new MatriceMorse<R>(Th.nt*2,Th.nt,0,0);
    MatriceMorse<R> *A0 = MatVFM01(pTh, pvper);
    KN<LeastSq2> geom(Th.nt);
    vector<vector<int> > lst(Th.nv);
    vector<vector<int> > ltt(Th.nt);
    R2 Pi[3];
    int no1=0,no2=0;
    ComputeCoefs ( Th,geom,order);
    for(long k=0; k<Th.nt; ++k)
    for(int j=0;j<3;++j)
    lst[FREEVOL_REPV(Th(k,j))].push_back(k);
    
    int icol=0;
    KN<int> col(std::max(nt,nv),icol);
    for(long k=0; k<Th.nt; ++k)
    {
        icol++;
        for(int j=0;j<3;++j)
        {
            long s=FREEVOL_REPV(Th(k,j));
            for(int l=0; l<lst[s].size(); ++l)
            {
                int kk = lst[s][l];
                if( col[kk] != icol)
                {
                    ltt[k].push_back(kk);
                    col[kk] = icol;
                }
            }
        }
    }
    icol=0;
    col=icol;
    // ltt = pattern of the matrix
    //  computation of the coefs ??
    for(long k=0; k<Th.nt; ++k)
    {
        LeastSq2 &gk = geom[k];
        const Triangle &K = Th[k];
        R2  G=K(GH);
        R2  P1[]= { (R2) K[0]-G, (R2) K[1]-G, (R2) K[2]-G};
        int lk[3];
        double cc[3] ={1,1,1};
        int aretesurlebord =0;
        for(int e=0; e<3;++e)
        {
            // search for the boundary edges
            int ee=e;long ke=Th.ElementAdj(k,ee);
            if(ke==k || ke <0) {
                cc[e]=0; // edge on the boundary (no adjacency)
                aretesurlebord++;
                lk[e]=-1;
            }
            else {
                lk[e]= ke;
                const Triangle &Ke=Th[ke];// adjacent triangle ...
                Pi[e]=Ke(GH)-G;
            }
        }
        
        if(gk.order==2)
        {// order 2
            no2++;
            for(int l=0; l<ltt[k].size(); ++l)
            {
                int kk = ltt[k][l];
                // compute coef a(k,kk) => u[i] = delta_i,kk
                // 2 case # kk \cup k == 1 or 2
                //  let s int intersection for k,kk, its number ks in k
                // u1[s] = A0(s,kk)
                // dU =
                //  contib k,k
                R dxa_k_kk=0;
                R dya_k_kk=0;
                if( k == kk)
                {
                    // the 3 vertices of k (index of vertex, not of edge: no cc[e] here)
                    R2 B1 = -gk.w2[0]*P1[0] - gk.w2[1]*P1[1] - gk.w2[2]*P1[2];
                    dxa_k_kk = (B1,gk.l1x);
                    dya_k_kk = (B1,gk.l1y);
                }
                icol++;
                int  s;
                for( int i=0; i< 3; ++i)
                col[FREEVOL_REPV(Th(kk,i))] = icol;
                for( int ks=0; ks< 3; ++ks)
                if( col[FREEVOL_REPV(s=Th(k,ks))] == icol)
                {   // s is in k and kk
                    R us =(*A0)(s,kk); // coef for
                    R2 B1 =(us*gk.w2[ks])*P1[ks];
                    dxa_k_kk += (B1,gk.l1x);
                    dya_k_kk += (B1,gk.l1y);
                }
                A(2*k,kk) =dxa_k_kk;
                A(2*k+1,kk) =dya_k_kk;
            }
        }
        else
        {//  order 1 ...
            no1++;
            // f = -1,-1,-1
            R2 B1 = - gk.w2[0]*Pi[0] - gk.w2[1]*Pi[1] - gk.w2[2]*Pi[2]   ;
            A(2*k,k)   = (B1,gk.l1x);
            A(2*k+1,k) = (B1,gk.l1y);
            
            for(int l=0; l<3; ++l)
            {
                
                // f_i = delta_il
                int kk = lk[l];
                if( kk >=0)
                {
                    R2 B1 =  gk.w2[l]*Pi[l]    ;
                    A(2*k,kk)    = (B1,gk.l1x);
                    A(2*k+1,kk)  = (B1,gk.l1y);
                }
            }
        }
    }
    delete A0;
    if(verbosity>5 &&!mpirank) cout << "Matgrads:: nb Triangle order1 :"<< no1 << " , order2 : "<< no2 << endl;
    return &A;
#undef FREEVOL_REPV
}

newpMatrice_Creuse<R> Mat_VFD(Stack stack,const Mesh *const &pTh ,const long &order)
{
    return newpMatrice_Creuse<R>(stack,Matgrads(pTh,order));
}
newpMatrice_Creuse<R> Mat_VFD(Stack stack,const Mesh *const &pTh )
{
    return newpMatrice_Creuse<R>(stack,Matgrads(pTh,3));
}
newpMatrice_Creuse<R> Mat_VFM01(Stack stack,const Mesh *const &pTh )
{
    return newpMatrice_Creuse<R>(stack,MatVFM01(pTh));
}

KN<double>*OrderVF(const Mesh *const &pTh, KN<double>*const &pkb , const long &order)
{
    KN<double> &kb = *pkb;
    const Mesh &Th = *pTh;
    //   double *pkb= Add2StackOfPtr2Free(stack, new double(Th.nt));
    //   KN_<double> kb(pkb,Th.nt);
    ffassert(kb.N()==Th.nt);// check size
    kb = double(order);
    if( order == 3)
    {
        //  search vexter on true boundaty
        KN<int> vb(Th.nv,0);
        for (long k=0; k<Th.nt; k++)
            for(int e=0;e<3;++e)
            {
                // search of the edge on the bdy
                int ee=e;long ke=Th.ElementAdj(k,ee);
                if(ke==k || ke<0) {//
                    vb[Th(k,(e+1)%3)]=1;
                    vb[Th(k,(e+2)%3)]=1;
                }
            }
        double oo[]={2.,1.,1.,2.};
        for (long k=0; k<Th.nt; k++)
            kb[k] =oo[vb[Th(k,0)]+ vb[Th(k,1)]+vb[Th(k,2)]];
    }
    return pkb;
}
KN<double> *OrderVF(const Mesh *const &pTh, KN<double>*const &pkb  )
{ return OrderVF(pTh,pkb, 3L);}

namespace Fem2D {// the Delaunay triangulation of buildmesh (src/femlib/mshptg.cpp)
int mshptg8_(double *cr, double *h, long *c, long *nu, long *nbs, long nbsmx, long *tri, long *arete, long nba,
             long *sd, long nbsd, long *reft, long *nbt, double coef, double puis, long *err);
}

// barycentermesh(Th): the mesh Th1 whose vertices are the barycenters of the triangles of Th (the vertex i of Th1:
// the barycenter of the triangle i of Th), for the coupling of the finite volumes (P0 on Th) and of the finite elements
// (P1 on Th1) of freevol_bbm2d.edp: the values of a P0 function of Th are the values of a P1 function of Th1, in the
// same order. The Delaunay triangulation of the barycenters and of the vertices of the border of Th, the edges of the
// border of Th kept (mshptg, as buildmesh), then only the triangles with their 3 vertices among the barycenters (the
// triangles with a vertex on the border removed: OrderVF + trunc); the triangles of Th1: label 0. The labels of the
// border of Th1 (trunc(..., flabel=labelP0)): labelP0, P0 on Th, = the label of the border edge of Th for the cells
// with an edge on the border and for their neighbours (the cells on the border last); the label of an edge of the
// border of Th1 = labelP0 at its middle; the middle in a cell without label (not on the border, not a neighbour):
// the label of the nearest edge of the border of Th.
// The internal border edges of Th (2 triangles) are not on the border: Th1 goes through them.
// A barycenter in no triangle of Th1 (a triangle of Th with 2 edges on the border, a mesh after adaptmesh): the
// vertices of the border of its Delaunay triangles are removed from the points and the triangulation is done again;
// error if it is still in no triangle
const Mesh *BarycenterMesh(const Mesh *const &pTh)
{
    const Mesh &Th = *pTh;
    const int nt = Th.nt;
    // the edges of the border of Th: not the internal border edges (an edge of 2 triangles: an interface between 2
    // regions, an old interface between the processes in a local mesh of a domain decomposition)
    vector<int> tb;
    for (int i = 0; i < Th.neb; ++i)
    {
        int e, k = Th.BoundaryElement(i, e), ee = e, kk = Th.ElementAdj(k, ee);
        if (kk == k || kk < 0) tb.push_back(i);
    }
    // the points: the barycenters (0..nt-1), then the vertices of the border of Th still in the triangulation
    vector<bool> isb(Th.nv, false), active(Th.nv, true);
    for (int i : tb) for (int j = 0; j < 2; ++j) isb[Th(Th.bedges[i][j])] = true;
    long *nu = 0;
    vector<int> kept;
    for (int iter = 0; ; ++iter)
    {
        KN<int> bv(Th.nv); bv = -1;
        vector<int> bpt;
        for (int v = 0; v < Th.nv; ++v) if (isb[v] && active[v]) { bv[v] = nt + bpt.size(); bpt.push_back(v); }
        long nbs = nt + bpt.size(), nba = 0;
        double *cr = new double[2*nbs + 2], *h = new double[nbs];
        for (int k = 0; k < nt; ++k) { R2 G = (R2(Th[k][0]) + R2(Th[k][1]) + R2(Th[k][2]))/3.; cr[2*k] = G.x; cr[2*k+1] = G.y; }
        for (size_t q = 0; q < bpt.size(); ++q) { cr[2*(nt+q)] = Th(bpt[q]).x; cr[2*(nt+q)+1] = Th(bpt[q]).y; }
        for (long i = 0; i < nbs; ++i) h[i] = 1;
        long *arete = new long[2*Th.neb + 2];// the edges of the border of Th (kept in the triangulation)
        for (int i : tb)
        {
            const int a = bv[Th(Th.bedges[i][0])], b = bv[Th(Th.bedges[i][1])];
            if (a >= 0 && b >= 0) { arete[2*nba] = a + 1; arete[2*nba+1] = b + 1; nba++; }
        }
        long nbtmax = 2*nbs, nbsd = -1, nbt = 0, err = 0;
        long *sd = new long[2]; sd[0] = -1; sd[1] = 0;
        long *c = new long[2*nbs], *tri = new long[4*nbs + 2], *reft = new long[nbtmax];
        delete [] nu;
        nu = new long[6*nbtmax];
        mshptg8_(cr, h, c, nu, &nbs, nbs, tri, arete, nba, sd, nbsd, reft, &nbt, .25, .75, &err);
        delete [] cr; delete [] h; delete [] arete; delete [] sd; delete [] c; delete [] tri; delete [] reft;
        if (err || nbt == 0) { delete [] nu; ExecError("barycentermesh: the Delaunay triangulation failed (mshptg)"); }
        // the triangles of Th1: the 3 vertices among the barycenters, the barycenter of the triangle in Th
        kept.clear();
        KN<int> used(nt); used = 0;
        for (long i = 0; i < nbt; ++i)
        {
            int a = nu[3*i] - 1, b = nu[3*i+1] - 1, d = nu[3*i+2] - 1;
            if (a >= nt || b >= nt || d >= nt) continue;// a vertex on the border of Th
            R2 Ga = (R2(Th[a][0]) + R2(Th[a][1]) + R2(Th[a][2]))/3., Gb = (R2(Th[b][0]) + R2(Th[b][1]) + R2(Th[b][2]))/3.,
               Gd = (R2(Th[d][0]) + R2(Th[d][1]) + R2(Th[d][2]))/3., G = (Ga + Gb + Gd)/3., Phat;
            bool outside;
            Th.Find(G, Phat, outside);
            if (outside) continue;// out of Th (Th not convex)
            kept.push_back(i);
            used[a]++; used[b]++; used[d]++;
        }
        // a barycenter in no triangle (all its triangles with a vertex of the border: a triangle of Th with 2 edges
        // on the border, a mesh after adaptmesh, ...): these vertices of the border are removed from the points and
        // the triangulation is done again
        int nlost = 0, first = -1, nrem = 0;
        for (int k = 0; k < nt; ++k) if (used[k] == 0) { nlost++; if (first < 0) first = k; }
        if (nlost == 0) break;
        for (long i = 0; i < nbt; ++i)
        {
            const int q[3] = {int(nu[3*i] - 1), int(nu[3*i+1] - 1), int(nu[3*i+2] - 1)};
            bool lost = false;
            for (int j = 0; j < 3; ++j) if (q[j] < nt && used[q[j]] == 0) lost = true;
            if (!lost) continue;
            for (int j = 0; j < 3; ++j) if (q[j] >= nt && active[bpt[q[j] - nt]]) { active[bpt[q[j] - nt]] = false; nrem++; }
        }
        if (verbosity > 1)
            cout << "  barycentermesh: " << nlost << " barycenters in no triangle, " << nrem << " vertices of the border removed from the triangulation" << endl;
        if (nrem == 0 || iter > 50)
        {
            R2 G = (R2(Th[first][0]) + R2(Th[first][1]) + R2(Th[first][2]))/3.;
            delete [] nu;
            cerr << "  barycentermesh: the barycenter (" << G.x << ", " << G.y << ") of the triangle " << first
                 << " of Th is in no triangle of Th1" << endl;
            ExecError("barycentermesh: a barycenter in no triangle (a triangle of Th with 2 edges on the border? buildmesh(..., splitpbedge=1))");
        }
    }
    // labelP0: the labels of the border of Th on the cells on the border and on their neighbours
    const long nolabel = LONG_MIN;
    KN<long> labelP0(nt); labelP0 = nolabel;
    for (int i : tb)
    {
        int e, k = Th.BoundaryElement(i, e);
        for (int j = 0; j < 3; ++j) { int jj = j, kk = Th.ElementAdj(k, jj); if (kk >= 0) labelP0[kk] = Th.bedges[i].lab; }
    }
    for (int i : tb) { int e, k = Th.BoundaryElement(i, e); labelP0[k] = Th.bedges[i].lab; }
    // the mesh: the vertices (the barycenters, in the order of the triangles of Th), the triangles, the border (the
    // edges of one triangle, oriented as in the triangle)
    Mesh::Vertex *v = new Mesh::Vertex[nt];
    for (int k = 0; k < nt; ++k) { R2 G = (R2(Th[k][0]) + R2(Th[k][1]) + R2(Th[k][2]))/3.; v[k].x = G.x; v[k].y = G.y; v[k].lab = 0; }
    int nt1 = kept.size();
    Mesh::Triangle *t = new Mesh::Triangle[nt1];
    map< pair<int,int>, int > edges;// the number of triangles of each edge
    map< pair<int,int>, pair<int,int> > oriented;// the edge oriented as in its (last) triangle
    for (int q = 0; q < nt1; ++q)
    {
        long i = kept[q];
        int iv[3] = {int(nu[3*i] - 1), int(nu[3*i+1] - 1), int(nu[3*i+2] - 1)};
        t[q].set(v, iv[0], iv[1], iv[2], 0);
        for (int e = 0; e < 3; ++e)
        {
            int a = iv[(e+1)%3], b = iv[(e+2)%3];
            pair<int,int> ab = make_pair(min(a,b), max(a,b));
            edges[ab]++; oriented[ab] = make_pair(a, b);
        }
    }
    delete [] nu;
    int nbe1 = 0;
    for (map< pair<int,int>, int >::const_iterator e = edges.begin(); e != edges.end(); ++e) if (e->second == 1) nbe1++;
    Mesh::BorderElement *be = new Mesh::BorderElement[nbe1];
    nbe1 = 0;
    for (map< pair<int,int>, int >::const_iterator e = edges.begin(); e != edges.end(); ++e)
        if (e->second == 1)
        {
            int a = oriented[e->first].first, b = oriented[e->first].second;
            R2 M = (R2(v[a]) + R2(v[b]))/2., Phat;// the middle of the edge
            bool outside;
            const Mesh::Triangle *K = Th.Find(M, Phat, outside);
            long lab = labelP0[Th(K)];
            if (lab == nolabel)// the label of the nearest edge of the border of Th
            {
                double dmin = 1e300;
                for (int i : tb)
                {
                    R2 A(Th.bedges[i][0]), AB(A, Th.bedges[i][1]), AM(A, M);
                    double s = max(0., min(1., (AM, AB)/(AB, AB)));
                    R2 D = AM - s*AB;
                    double d = (D, D);
                    if (d < dmin) { dmin = d; lab = Th.bedges[i].lab; }
                }
            }
            be[nbe1++] = Mesh::BorderElement(v, a, b, lab);
        }
    Mesh *pTh1 = new Mesh(nt, nt1, nbe1, v, t, be);
    pTh1->MakeQuadTree();// for the interpolation of the functions on Th1
    if (verbosity > 1) cout << "  barycentermesh: " << nt << " vertices, " << nt1 << " triangles, " << nbe1 << " border edges" << endl;
    return pTh1;
}

// ---------------------------------------------------------------------------------------------------------------------
// barycentermesh(Th, addborder=1): the same mesh with the border of Th: the vertices are the barycenters of the triangles
//   of Th (0..nt-1: the vertex i is still the barycenter of the triangle i), then the vertices of the border of Th
//   (nt, nt+1, ...), the triangles of the Delaunay triangulation which keeps the edges of the border of Th (in Th:
//   Th not convex), so Th1 covers Th and its border is the border of Th, with its labels. For the finite elements
//   with conditions on the true border (a wall: u = 0 at the vertices of the wall, not at the barycenters of the
//   cells of the border); the vertices of the border belong to no cell (no mass in a lumped mass matrix of the cells).
static const Mesh *BarycenterMeshBorder(const Mesh *const &pTh)
{
    const Mesh &Th = *pTh;
    const int nt = Th.nt;
    vector<int> tb;// the edges of the border of Th (not the internal border edges)
    for (int i = 0; i < Th.neb; ++i)
    {
        int e, k = Th.BoundaryElement(i, e), ee = e, kk = Th.ElementAdj(k, ee);
        if (kk == k || kk < 0) tb.push_back(i);
    }
    vector<bool> isb(Th.nv, false);
    for (int i : tb) for (int j = 0; j < 2; ++j) isb[Th(Th.bedges[i][j])] = true;
    KN<int> bv(Th.nv); bv = -1;
    vector<int> bpt;
    for (int v = 0; v < Th.nv; ++v) if (isb[v]) { bv[v] = nt + bpt.size(); bpt.push_back(v); }
    long nbs = nt + bpt.size(), nba = 0;
    vector<R2> P(nbs);
    for (int k = 0; k < nt; ++k) P[k] = (R2(Th[k][0]) + R2(Th[k][1]) + R2(Th[k][2]))/3.;
    for (size_t q = 0; q < bpt.size(); ++q) P[nt+q] = R2(Th(bpt[q]).x, Th(bpt[q]).y);
    double *cr = new double[2*nbs + 2], *h = new double[nbs];
    for (long i = 0; i < nbs; ++i) { cr[2*i] = P[i].x; cr[2*i+1] = P[i].y; h[i] = 1; }
    long *arete = new long[2*Th.neb + 2];// the edges of the border of Th (kept in the triangulation)
    for (int i : tb) { arete[2*nba] = bv[Th(Th.bedges[i][0])] + 1; arete[2*nba+1] = bv[Th(Th.bedges[i][1])] + 1; nba++; }
    long nbtmax = 2*nbs, nbsd = -1, nbt = 0, err = 0;
    long *sd = new long[2]; sd[0] = -1; sd[1] = 0;
    long *c = new long[2*nbs], *tri = new long[4*nbs + 2], *reft = new long[nbtmax], *nu = new long[6*nbtmax];
    mshptg8_(cr, h, c, nu, &nbs, nbs, tri, arete, nba, sd, nbsd, reft, &nbt, .25, .75, &err);
    delete [] cr; delete [] h; delete [] arete; delete [] sd; delete [] c; delete [] tri; delete [] reft;
    if (err || nbt == 0) { delete [] nu; ExecError("barycentermesh: the Delaunay triangulation failed (mshptg)"); }
    vector<long> kept;// the triangles in Th
    KN<int> used(nt); used = 0;
    map< pair<int,int>, int > edges;// the number of kept triangles of each edge
    for (long i = 0; i < nbt; ++i)
    {
        const int q[3] = {int(nu[3*i] - 1), int(nu[3*i+1] - 1), int(nu[3*i+2] - 1)};
        R2 G = (P[q[0]] + P[q[1]] + P[q[2]])/3., Phat;
        bool outside;
        Th.Find(G, Phat, outside);
        if (outside) continue;// out of Th (Th not convex)
        kept.push_back(i);
        for (int j = 0; j < 3; ++j)
        {
            if (q[j] < nt) used[q[j]]++;
            const int a = q[(j+1)%3], b = q[(j+2)%3];
            edges[make_pair(min(a,b), max(a,b))]++;
        }
    }
    for (int k = 0; k < nt; ++k)
        if (used[k] == 0) { delete [] nu; ExecError("barycentermesh (addborder=1): a barycenter in no triangle of Th1"); }
    Mesh::Vertex *v = new Mesh::Vertex[nbs];
    for (long i = 0; i < nbs; ++i) { v[i].x = P[i].x; v[i].y = P[i].y; v[i].lab = i < nt ? 0 : Th(bpt[i-nt]).lab; }
    const int nt1 = kept.size();
    Mesh::Triangle *t = new Mesh::Triangle[nt1];
    for (int q = 0; q < nt1; ++q) t[q].set(v, int(nu[3*kept[q]] - 1), int(nu[3*kept[q]+1] - 1), int(nu[3*kept[q]+2] - 1), 0);
    delete [] nu;
    // the border: the edges of the border of Th (each one in one triangle of Th1), no other edge in one triangle
    int n1 = 0;
    for (map< pair<int,int>, int >::const_iterator e = edges.begin(); e != edges.end(); ++e) if (e->second == 1) n1++;
    Mesh::BorderElement *be = new Mesh::BorderElement[tb.size()];
    int nbe1 = 0;
    for (int i : tb)
    {
        const int a = bv[Th(Th.bedges[i][0])], b = bv[Th(Th.bedges[i][1])];
        map< pair<int,int>, int >::const_iterator e = edges.find(make_pair(min(a,b), max(a,b)));
        if (e == edges.end() || e->second != 1) ExecError("barycentermesh (addborder=1): an edge of the border of Th is not an edge of Th1");
        be[nbe1++] = Mesh::BorderElement(v, a, b, Th.bedges[i].lab);
    }
    if (n1 != nbe1) ExecError("barycentermesh (addborder=1): Th1 does not cover Th (edges in one triangle which are not on the border)");
    Mesh *pTh1 = new Mesh(nbs, nt1, nbe1, v, t, be);
    pTh1->MakeQuadTree();
    if (verbosity > 1) cout << "  barycentermesh (addborder=1): " << nbs << " vertices (" << nt << " barycenters), " << nt1 << " triangles, " << nbe1 << " border edges" << endl;
    return pTh1;
}

// barycentermesh(Th3), splitpbface(Th3): the 3D versions
// mesh3 Th1 = barycentermesh(Th);
//   the vertex i of Th1 = the barycenter of the tetrahedron i of Th: the values of a P0 function of Th are the values
//   of a P1 function of Th1, in the same order (the coupling finite volumes P0 on Th / finite elements P1 on Th1, as
//   barycentermesh(Th) in 2D). The tetrahedra of Th1: label 0; the border of Th1: the label of the nearest border
//   triangle of Th.
//   2 constructions:
//   1) the dual cells (the connectivity of Th, no Delaunay triangulation): exact on the structured meshes (cube),
//      where the barycenters are on common spheres (flat tetrahedra with a Delaunay triangulation); kept if every
//      dual cell is cut in tetrahedra of positive volume;
//   2) otherwise (the meshes without structure: dual cells not convex): the Delaunay triangulation (TetGen) of the
//      barycenters and of the vertices of the border of Th, then only the tetrahedra with their 4 vertices among the
//      barycenters, in Th (Th not convex) and not flat; done again without the vertices of the border around a
//      barycenter in no tetrahedron. TetGen is not in the kernel: the plugin tetgen is loaded by barycentermesh.
//   barycentermesh(Th, method): 0 (default) and 2: 2) (it does not depend on the numbering of Th), 1: only 1)
//   A barycenter in no tetrahedron of Th1: error.
// mesh3 Th = splitpbface(Th);  no tetrahedron with 2 faces on the border (the 3D version of buildmesh(...,
//   splitpbedge=1)): each tetrahedron with 2 faces or more on the border is cut in 4 by its barycenter; the condition
//   on Th for barycentermesh (a warning otherwise)

// the Delaunay triangulation of np points (xyz: 3*np coordinates) -> the 4 vertices of each tetrahedron in tets, the
// number of points of the triangulation returned; given by the plugin tetgen when it is loaded (TetGen is not in the
// kernel)
int (*ffDelaunay3d)(int np, const double *xyz, std::vector<int> &tets) = 0;
void ffSetDelaunay3d(int (*f)(int, const double *, std::vector<int> &)) { ffDelaunay3d = f; }
extern bool load(string ss);// src/fflib/load.cpp

// the label of a triangle of the border of Th1 (the barycenters k of 3 tetrahedra of Th, its center M): the label of
// the nearest border triangle of Th, among the ones of the vertices of these 3 tetrahedra (all of them if none)
static long NearestBorderLabel(const Mesh3 &Th, const vector< vector<int> > &bf, const int *k, const R3 &M)
{
    double dmin = 1e300; long lab = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 4; ++j)
        {
            const vector<int> &F = bf[Th(k[i], j)];
            for (size_t q = 0; q < F.size(); ++q)
            {
                const Mesh3::BorderElement &B = Th.be(F[q]);
                R3 D = (R3(B[0]) + R3(B[1]) + R3(B[2]))/3. - M;
                double d = (D, D);
                if (d < dmin) { dmin = d; lab = B.lab; }
            }
        }
    if (dmin < 1e300) return lab;
    for (int i = 0; i < Th.nbe; ++i)
    {
        const Mesh3::BorderElement &B = Th.be(i);
        R3 D = (R3(B[0]) + R3(B[1]) + R3(B[2]))/3. - M;
        double d = (D, D);
        if (d < dmin) { dmin = d; lab = B.lab; }
    }
    return lab;
}

// a polygon of barycenters (the points poly of G, around the axis e: the edge of Th, or the normal to the border) cut
// in triangles, seen in projection along e: from one vertex (the largest smallest area, all > 0), otherwise ear by ear
// (the largest ear without other vertex inside); the result depends only on the polygon (the same in the 2 dual cells)
static void CutPolygon(const vector<R3> &G, vector<int> poly, R3 e, vector< std::array<int, 3> > &out)
{
    typedef std::array<int, 3> Tri;
    const int m = poly.size();
    if (m < 3) return;
    std::rotate(poly.begin(), std::min_element(poly.begin(), poly.end()), poly.end());
    auto area = [&](int a, int b, int c) { return (((G[b] - G[a])^(G[c] - G[a])), e); };
    double tot = 0;
    for (int i = 1; i + 1 < m; ++i) tot += area(poly[0], poly[i], poly[i+1]);
    if (tot < 0) { e = -e; tot = -tot; }
    const double eps = 1e-10*tot;
    int sb = -1; double abest = eps;
    for (int st = 0; st < m; ++st)
    {
        double amin = 1e300;
        for (int i = 1; i + 1 < m; ++i) amin = min(amin, area(poly[st], poly[(st+i)%m], poly[(st+i+1)%m]));
        if (amin > abest*(1 + 1e-8)) { abest = amin; sb = st; }
    }
    if (sb >= 0)
    {
        for (int i = 1; i + 1 < m; ++i) { Tri T = {{poly[sb], poly[(sb+i)%m], poly[(sb+i+1)%m]}}; out.push_back(T); }
        return;
    }
    vector<int> P(poly);
    while (P.size() > 3)
    {
        const int n = P.size();
        int ib = -1; double ab = -1e300;
        for (int pass = 0; pass < 2 && ib < 0; ++pass)// the second pass: any ear (no valid one)
            for (int i = 0; i < n; ++i)
            {
                const int a = P[(i+n-1)%n], b = P[i], c = P[(i+1)%n];
                double ar = area(a, b, c);
                bool ok = pass == 1 || ar > eps;
                for (int j = 0; j < n && ok && pass == 0; ++j)
                {
                    const int w = P[j];
                    if (w == a || w == b || w == c) continue;
                    if (area(a, b, w) > eps && area(b, c, w) > eps && area(c, a, w) > eps) ok = false;
                }
                if (ok && ar > ab) { ab = ar; ib = i; }
            }
        Tri T = {{P[(ib+n-1)%n], P[ib], P[(ib+1)%n]}};
        out.push_back(T);
        P.erase(P.begin() + ib);
    }
    Tri T = {{P[0], P[1], P[2]}};
    out.push_back(T);
}

// 1) the dual cells: the dual cell of each vertex a of Th
//   - an edge (a,b) of Th: the ring of the tetrahedra around it, their barycenters = a polygon, a face of the dual
//     cells of a and of b, cut in triangles (CutPolygon, the same triangles in the 2 cells);
//   - a vertex a on the border: the dual cell is closed by the polygon of the barycenters of the tetrahedra of the
//     border triangles around a (the border of Th1, the label of the nearest of these border triangles);
//   - the dual cell of a (a closed surface of triangles): cut in tetrahedra from one of its vertices (the vertex with
//     the largest smallest tetrahedron).
// 0: not clean (a dual cell not star-shaped from one of its vertices, a flat tetrahedron, a barycenter in no
// tetrahedron)
static Mesh3 *DualCellsBarycenterMesh3(const Mesh3 &Th)
{
    const int nt = Th.nt, nv = Th.nv;
    typedef std::array<int, 3> Tri;
    vector<R3> G(nt);// the barycenters
    for (int k = 0; k < nt; ++k) G[k] = (R3(Th[k][0]) + R3(Th[k][1]) + R3(Th[k][2]) + R3(Th[k][3]))/4.;
    vector< vector<Tri> > cell(nv);// the triangles of the surface of the dual cell of each vertex of Th
    // 1. the polygons of the edges of Th
    static const int nvedge[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
    set< pair<int,int> > seen;
    for (int k = 0; k < nt; ++k)
        for (int e = 0; e < 6; ++e)
        {
            const int a = Th(k, nvedge[e][0]), b = Th(k, nvedge[e][1]);
            if (!seen.insert(make_pair(min(a,b), max(a,b))).second) continue;
            // the 2 tetrahedra adjacent to cur by the 2 faces containing the edge (a,b) (-1: the border)
            auto nbrs = [&](int cur, int *n) {
                int q = 0;
                for (int l = 0; l < 4; ++l)
                    if (Th(cur, l) != a && Th(cur, l) != b) { int f = l, kk = Th.ElementAdj(cur, f); n[q++] = (kk >= 0 && kk != cur) ? kk : -1; }
            };
            int n[2], start = k;
            bool open = false;
            nbrs(k, n);
            if (n[0] < 0) open = true;
            else
            {// back to the border (open ring) or to k (closed ring)
                int p = k, c = n[0];
                for (int it = 0; it < nt && c != k; ++it)
                {
                    int m[2]; nbrs(c, m);
                    int nx = (m[0] == p) ? m[1] : m[0];
                    if (nx < 0) { start = c; open = true; break; }
                    p = c; c = nx;
                }
            }
            vector<int> ring(1, start);
            for (int prev = -1, cur = start; (int) ring.size() <= nt;)
            {
                int m[2]; nbrs(cur, m);
                int nx = (prev < 0) ? ((open && m[0] < 0) ? m[1] : m[0]) : ((m[0] == prev) ? m[1] : m[0]);
                if (nx < 0 || nx == start) break;
                ring.push_back(nx); prev = cur; cur = nx;
            }
            if (ring.size() < 3) continue;
            vector<Tri> PT;
            CutPolygon(G, ring, R3(Th(a), Th(b)), PT);
            for (size_t i = 0; i < PT.size(); ++i) { cell[a].push_back(PT[i]); cell[b].push_back(PT[i]); }
        }
    // 2. the vertices of the border: the polygon of the barycenters of the tetrahedra of the border triangles around
    map<Tri, long> caplab;// the label of the triangles of the border of Th1
    vector<bool> onborder(nv, false);
    {
        vector< vector<int> > bf(nv);// the border triangles of each vertex
        for (int i = 0; i < Th.nbe; ++i) for (int j = 0; j < 3; ++j) { bf[Th(Th.be(i)[j])].push_back(i); onborder[Th(Th.be(i)[j])] = true; }
        for (int a = 0; a < nv; ++a)
        {
            const vector<int> &F = bf[a];
            if (F.size() < 3) continue;
            // the border triangles around a, in order (2 consecutive triangles share an edge)
            vector<int> order(1, 0);
            vector<bool> done(F.size(), false); done[0] = true;
            int last = -1;// the vertex of the edge (a,last) to cross
            for (int j = 0; j < 3; ++j) { int w = Th(Th.be(F[0])[j]); if (w != a) last = w; }
            bool ok = true;
            while (order.size() < F.size() && ok)
            {
                ok = false;
                for (size_t q = 0; q < F.size() && !ok; ++q)
                {
                    if (done[q]) continue;
                    int w[3] = {(int) Th(Th.be(F[q])[0]), (int) Th(Th.be(F[q])[1]), (int) Th(Th.be(F[q])[2])};
                    for (int j = 0; j < 3; ++j)
                        if (w[j] == last)
                        {
                            for (int l = 0; l < 3; ++l) if (w[l] != a && w[l] != last) { last = w[l]; break; }
                            order.push_back(q); done[q] = true; ok = true; break;
                        }
                }
            }
            if (!ok) continue;// not a simple fan of border triangles
            vector<int> poly;
            for (size_t q = 0; q < order.size(); ++q)
            {
                int f, k = Th.BoundaryElement(F[order[q]], f);
                if (poly.empty() || poly.back() != k) poly.push_back(k);
            }
            while (poly.size() > 1 && poly.back() == poly.front()) poly.pop_back();
            if (poly.size() < 3) continue;
            R3 nrm(0., 0., 0.);// the normal to the border at a
            for (size_t q = 0; q < F.size(); ++q) { const Mesh3::BorderElement &B = Th.be(F[q]); nrm += (R3(B[0], B[1])^R3(B[0], B[2])); }
            vector<Tri> PT;
            CutPolygon(G, poly, nrm, PT);
            for (size_t i = 0; i < PT.size(); ++i)
            {
                Tri T = PT[i];
                cell[a].push_back(T);
                R3 M = (G[T[0]] + G[T[1]] + G[T[2]])/3.;
                double dmin = 1e300; long lab = 0;
                for (size_t q = 0; q < F.size(); ++q)
                {
                    const Mesh3::BorderElement &B = Th.be(F[q]);
                    R3 D = (R3(B[0]) + R3(B[1]) + R3(B[2]))/3. - M;
                    double d = (D, D);
                    if (d < dmin) { dmin = d; lab = B.lab; }
                }
                Tri key = T; sort(key.begin(), key.end());
                caplab[key] = lab;
            }
        }
    }
    // 3. the dual cells cut in tetrahedra
    vector< std::array<int, 4> > tets;
    set<Tri> skipped;// the triangles of the dual cells skipped
    KN<int> used(nt); used = 0;
    long nopen = 0, nflat = 0, nbad = 0, ncells = 0;
    for (int a = 0; a < nv; ++a)
    {
        const vector<Tri> &S = cell[a];
        if (S.size() < 4)
        {
            for (size_t i = 0; i < S.size(); ++i) { Tri key = S[i]; sort(key.begin(), key.end()); skipped.insert(key); }
            continue;
        }
        map< pair<int,int>, int > ne;// a closed surface: each edge in 2 triangles
        for (size_t i = 0; i < S.size(); ++i)
            for (int j = 0; j < 3; ++j) { int p = S[i][j], q = S[i][(j+1)%3]; ne[make_pair(min(p,q), max(p,q))]++; }
        bool closed = true;
        for (map< pair<int,int>, int >::const_iterator e = ne.begin(); e != ne.end(); ++e) if (e->second != 2) closed = false;
        if (!closed)
        {// skipped: its triangles are on the border of Th1
            nopen++;
            for (size_t i = 0; i < S.size(); ++i) { Tri key = S[i]; sort(key.begin(), key.end()); skipped.insert(key); }
            continue;
        }
        ncells++;
        set<int> verts;
        R3 C(0., 0., 0.);
        for (size_t i = 0; i < S.size(); ++i) for (int j = 0; j < 3; ++j) verts.insert(S[i][j]);
        for (set<int>::const_iterator p = verts.begin(); p != verts.end(); ++p) C += G[*p];
        C /= double(verts.size());
        // the orientation of the triangles: the same on the whole surface (2 triangles of an edge: the edge in the 2
        // directions), then outward (the volume of the cell > 0)
        vector<double> sgn(S.size(), 0.);
        {
            map< pair<int,int>, vector<int> > te;// the triangles of each edge
            for (size_t i = 0; i < S.size(); ++i)
                for (int j = 0; j < 3; ++j) { int p = S[i][j], q = S[i][(j+1)%3]; te[make_pair(min(p,q), max(p,q))].push_back(i); }
            vector<int> stack(1, 0);
            sgn[0] = 1.;
            while (!stack.empty())
            {
                int i = stack.back(); stack.pop_back();
                for (int j = 0; j < 3; ++j)
                {
                    int p = S[i][j], q = S[i][(j+1)%3];
                    const vector<int> &T2 = te[make_pair(min(p,q), max(p,q))];
                    int o = (T2[0] == i) ? T2[1] : T2[0];
                    if (sgn[o] != 0.) continue;
                    bool same = false;// the edge (p,q) in the same direction in the triangle o ?
                    for (int l = 0; l < 3; ++l) if (S[o][l] == p && S[o][(l+1)%3] == q) same = true;
                    sgn[o] = same ? -sgn[i] : sgn[i];
                    stack.push_back(o);
                }
            }
        }
        double vol = 0;
        for (size_t i = 0; i < S.size(); ++i) vol += sgn[i]*det(C, G[S[i][0]], G[S[i][1]], G[S[i][2]]);
        if (vol < 0) { vol = -vol; for (size_t i = 0; i < S.size(); ++i) sgn[i] = -sgn[i]; }
        int best = -1; double vbest = -1e300;
        for (set<int>::const_iterator p = verts.begin(); p != verts.end(); ++p)
        {
            double m = 1e300;
            for (size_t i = 0; i < S.size(); ++i)
            {
                if (S[i][0] == *p || S[i][1] == *p || S[i][2] == *p) continue;
                m = min(m, sgn[i]*det(G[*p], G[S[i][0]], G[S[i][1]], G[S[i][2]]));
            }
            if (m > vbest) { vbest = m; best = *p; }
        }
        if (vbest <= 1e-10*vol) nbad++;// not star-shaped from one of its vertices: the Delaunay version
        for (size_t i = 0; i < S.size(); ++i)
        {
            if (S[i][0] == best || S[i][1] == best || S[i][2] == best) continue;
            double d = det(G[best], G[S[i][0]], G[S[i][1]], G[S[i][2]]);
            if (sgn[i]*d <= 1e-10*vol) { nflat++; continue; }
            std::array<int, 4> T = {{best, S[i][0], S[i][1], S[i][2]}};
            if (d < 0) swap(T[1], T[2]);
            tets.push_back(T);
            for (int j = 0; j < 4; ++j) used[T[j]]++;
        }
    }
    bool clean = nbad == 0 && nflat == 0;
    for (int k = 0; k < nt && clean; ++k) if (used[k] == 0) clean = false;// a barycenter in no tetrahedron
    if (verbosity > 1)
        cout << "  barycentermesh (3d, dual cells): " << nt << " vertices, " << tets.size() << " tetrahedra, " << ncells
             << " dual cells, " << nopen << " not closed (skipped), " << nbad << " not star-shaped, " << nflat
             << " flat or reversed tetrahedra" << (clean ? "" : " -> the Delaunay version") << endl;
    if (!clean) return 0;
    // 4. the mesh: the border = the faces of one tetrahedron
    static const int nvface[4][3] = {{3,2,1}, {0,2,3}, {3,1,0}, {0,1,2}};
    map< Tri, pair<int, Tri> > faces;
    for (size_t i = 0; i < tets.size(); ++i)
        for (int f = 0; f < 4; ++f)
        {
            Tri T = {{tets[i][nvface[f][0]], tets[i][nvface[f][1]], tets[i][nvface[f][2]]}}, key = T;
            sort(key.begin(), key.end());
            pair<int, Tri> &F = faces[key];
            F.first++; F.second = T;
        }
    // a face of one tetrahedron: on the border of Th1 if it is a triangle of the polygons of the border or of a dual
    // cell skipped; the other ones (inside, near a flat rest dropped) are not border triangles
    int nbe1 = 0;
    for (map< Tri, pair<int, Tri> >::iterator F = faces.begin(); F != faces.end(); ++F)
        if (F->second.first == 1)
        {
            if (caplab.count(F->first) || skipped.count(F->first)) nbe1++;
            else F->second.first = -1;// inside
        }
    Vertex3 *v = new Vertex3[nt];
    for (int k = 0; k < nt; ++k) { v[k].x = G[k].x; v[k].y = G[k].y; v[k].z = G[k].z; v[k].lab = 0; }
    Tet *t = new Tet[tets.size()];
    for (size_t i = 0; i < tets.size(); ++i) { int iv[4] = {tets[i][0], tets[i][1], tets[i][2], tets[i][3]}; t[i].set(v, iv, 0); }
    Triangle3 *b = new Triangle3[nbe1];
    nbe1 = 0;
    for (map< Tri, pair<int, Tri> >::const_iterator F = faces.begin(); F != faces.end(); ++F)
    {
        if (F->second.first != 1) continue;
        long lab = 0;
        map<Tri, long>::const_iterator c = caplab.find(F->first);
        if (c != caplab.end()) lab = c->second;
        else
        {// not a triangle of the polygons of the border: the label of the nearest border triangle of Th
            R3 M = (G[F->first[0]] + G[F->first[1]] + G[F->first[2]])/3.;
            double dmin = 1e300;
            for (int i = 0; i < Th.nbe; ++i)
            {
                const Mesh3::BorderElement &B = Th.be(i);
                R3 D = (R3(B[0]) + R3(B[1]) + R3(B[2]))/3. - M;
                double d = (D, D);
                if (d < dmin) { dmin = d; lab = B.lab; }
            }
        }
        int iv[3] = {F->second.second[0], F->second.second[1], F->second.second[2]};
        b[nbe1++].set(v, iv, lab);
    }
    return new Mesh3(nt, (int) tets.size(), nbe1, v, t, b);
}


// the flat tetrahedra of a Delaunay triangulation (4 points on a circle: a flat quadrilateral with its 2 diagonals,
// |det| <= vflat) removed by edge removal: the ring of the tetrahedra around one of the 2 diagonals (u,w), a polygon
// r_0..r_m-1 around it, is replaced by the tetrahedra (triangle, u) and (triangle, w) of a triangulation of this
// polygon from one of its vertices; done if the new tetrahedra fill the same volume (the sum of the volumes kept) with
// less flat tetrahedra, or as many but never met (the flat tetrahedron moves). A simple removal breaks the continuity of the P1 functions (the 2 sides with different diagonals).
// The flat tetrahedra not removed this way (the ring not closed: near the border, ...) are moved to rest
static void RemoveFlatTets(const vector<R3> &G, vector< std::array<int, 4> > &T, double vflat,
                           vector< std::array<int, 4> > &rest, long &nflip)
{
    typedef std::array<int, 4> Tet4;
    auto vol = [&](const Tet4 &K) { return fabs(det(G[K[0]], G[K[1]], G[K[2]], G[K[3]])); };
    // flat: |det| <= vflat hmax^2 (hmax the longest edge, vflat = 1e-12 L: the rounding errors), a test which depends
    // only on the tetrahedron (not on the mean volume of the mesh: the same on 2 processes)
    auto isflat = [&](const Tet4 &K) {
        double h2 = 0;
        for (int j = 0; j < 4; ++j) for (int l = j + 1; l < 4; ++l) { R3 D = G[K[l]] - G[K[j]]; h2 = max(h2, (D, D)); }
        return vol(K) <= vflat*h2;
    };
    static const int pairs[3][4] = {{0,1,2,3}, {0,2,1,3}, {0,3,1,2}};
    set<Tet4> seen;// the flat tetrahedra already met (more than 4 points on a circle: a flat tetrahedron may only move)
    for (size_t i = 0; i < T.size();)
    {
        if (!isflat(T[i])) { ++i; continue; }
        const Tet4 K = T[i];
        { Tet4 key = K; sort(key.begin(), key.end()); seen.insert(key); }
        bool done = false;
        // the 2 diagonals of the flat quadrilateral: the 2 opposite edges which cross
        R3 n(0., 0., 0.);
        for (int j = 1; j < 4; ++j) for (int l = j + 1; l < 4; ++l)
        { R3 c = (G[K[j]] - G[K[0]])^(G[K[l]] - G[K[0]]); if ((c, c) > (n, n)) n = c; }
        for (int p = 0; p < 3 && !done; ++p)
        {
            const int A = K[pairs[p][0]], B = K[pairs[p][1]], C = K[pairs[p][2]], D = K[pairs[p][3]];
            auto side = [&](int P, int Q, int R) { return (((G[Q] - G[P])^(G[R] - G[P])), n); };
            if (!(side(A, B, C)*side(A, B, D) < 0 && side(C, D, A)*side(C, D, B) < 0)) continue;
            for (int q = 0; q < 2 && !done; ++q)
            {
                const int u = q ? C : A, w = q ? D : B;// the edge to remove
                vector<int> ring;// the tetrahedra around (u,w)
                vector< pair<int,int> > oth;// their 2 other vertices
                for (size_t k = 0; k < T.size(); ++k)
                {
                    int o[2], no = 0, nuw = 0;
                    for (int j = 0; j < 4; ++j) { if (T[k][j] == u || T[k][j] == w) nuw++; else if (no < 2) o[no++] = T[k][j]; }
                    if (nuw == 2) { ring.push_back(k); oth.push_back(make_pair(o[0], o[1])); }
                }
                const int m = ring.size();
                if (m < 3) continue;
                // the polygon: the tetrahedra in order around the edge, closed
                vector<int> poly; vector<bool> used(m, false);
                poly.push_back(oth[0].first); poly.push_back(oth[0].second); used[0] = true;
                bool ok = true;
                for (int step = 1; step < m && ok; ++step)
                {
                    ok = false;
                    for (int k = 0; k < m && !ok; ++k)
                    {
                        if (used[k]) continue;
                        int nx = -1;
                        if (oth[k].first == poly.back()) nx = oth[k].second; else if (oth[k].second == poly.back()) nx = oth[k].first;
                        if (nx < 0) continue;
                        used[k] = true; ok = true;
                        if (step < m - 1) poly.push_back(nx); else ok = (nx == poly[0]);
                    }
                }
                if (!ok || (int) poly.size() != m) continue;
                double vold = 0;
                int nfold = 0;// the flat tetrahedra of the ring
                for (int k = 0; k < m; ++k) { double v = vol(T[ring[k]]); vold += v; if (isflat(T[ring[k]])) nfold++; }
                // the best triangulation of the polygon from one vertex: less flat tetrahedra, or as many but new
                // ones (more than 4 points on a circle: the flat tetrahedron moves, to be removed from its new
                // place), then the largest smallest volume
                int sb = -1, nfbest = nfold + 1; double vbest = 0;
                for (int st = 0; st < m; ++st)
                {
                    double vmin = 1e300, vnew = 0;
                    int nf = 0;
                    for (int j = 1; j + 1 < m; ++j)
                        for (int e = 0; e < 2; ++e)
                        {
                            Tet4 N = {{poly[st], poly[(st+j)%m], poly[(st+j+1)%m], e ? w : u}};
                            double v = vol(N);
                            vnew += v;
                            if (isflat(N)) { nf++; sort(N.begin(), N.end()); if (seen.count(N)) nf = m + m; } else vmin = min(vmin, v);
                        }
                    if (fabs(vnew - vold) > 1e-8*vold || nf > nfold) continue;
                    if (nf < nfbest || (nf == nfbest && vmin > vbest)) { nfbest = nf; vbest = vmin; sb = st; }
                }
                if (sb < 0) continue;
                vector<Tet4> N2;
                for (size_t k = 0; k < T.size(); ++k) if (std::find(ring.begin(), ring.end(), (int) k) == ring.end()) N2.push_back(T[k]);
                for (int j = 1; j + 1 < m; ++j)
                    for (int e = 0; e < 2; ++e)
                    {
                        Tet4 N = {{poly[sb], poly[(sb+j)%m], poly[(sb+j+1)%m], e ? w : u}};
                        if (det(G[N[0]], G[N[1]], G[N[2]], G[N[3]]) < 0) swap(N[1], N[2]);
                        N2.push_back(N);
                    }
                T.swap(N2);
                nflip++; done = true;
            }
        }
        if (done) { i = 0; continue; }// the numbers of the tetrahedra changed
        rest.push_back(K);
        T.erase(T.begin() + i);
    }
}

// the Delaunay triangulation made independent of the numbering and of the order of the points: where 5 points or
// more are on the same empty sphere (the barycenters of a structured part of Th), the Delaunay triangulation is not
// unique: TetGen cuts the Delaunay polyhedron (the convex hull of these points) in one way or another, with flat
// tetrahedra (4 points on a circle). Here each such polyhedron is cut again by a rule which depends only on the
// coordinates of its points (a pulling triangulation): v0 = its smallest vertex (x, then y, then z), each face (a
// convex polygon) which does not contain v0 is cut in triangles from its own smallest vertex, and each triangle
// gives a tetrahedron with v0. A face between 2 polyhedra is cut in the same way from both sides (also a face which
// contains v0: it is cut from v0, its smallest vertex): the result is conforming, without flat tetrahedron, and the
// same on 2 processes which see these points with other numbers.
//   the points are the same numbers on all the processes (the barycenters are computed from the vertices of the
//   tetrahedron in a fixed order) and TetGen is called without tolerance: the Delaunay triangulation is unique except
//   in these polyhedra (the vertices of mmg3d, known at about 1e-9 of the size of the mesh, give points nearly on a
//   sphere: one triangulation, with thin tetrahedra which are kept)
//   the polyhedra: the fat tetrahedra (|det| >= 1e-4 hmax^3: their 4 points give their sphere) with a common vertex
//   and the same sphere (the 4 points of one at less than 1e-11 L of the sphere of the other, L the size of the
//   bounding box: the rounding errors); a tetrahedron is flat if |det| <= 1e-12 L hmax^2; the thin and flat
//   tetrahedra (4 points on a circle, in a polyhedron or in a face between 2 polyhedra) with their 4 points in a
//   polyhedron are replaced with it; the points of a polyhedron are taken in their order (x, y, z), not in the one
//   of their numbers
//   ncl: the polyhedra cut again, nfail: the ones left as they were (the new tetrahedra do not fill the same volume,
//   more than 64 points)
static void CanonicalCospherical(int np, const double *xyz, vector<int> &dt, long &ncl, long &nfail)
{
    typedef std::array<int, 4> Tet4;
    auto P = [&](int i) { return R3(xyz[3*i], xyz[3*i+1], xyz[3*i+2]); };
    const int nT = dt.size()/4;
    ncl = nfail = 0;
    if (!nT) return;
    R3 bmin = P(0), bmax = P(0);
    for (int i = 1; i < np; ++i)
    {
        R3 Q = P(i);
        bmin.x = min(bmin.x, Q.x); bmin.y = min(bmin.y, Q.y); bmin.z = min(bmin.z, Q.z);
        bmax.x = max(bmax.x, Q.x); bmax.y = max(bmax.y, Q.y); bmax.z = max(bmax.z, Q.z);
    }
    const double L = max(max(bmax.x - bmin.x, bmax.y - bmin.y), bmax.z - bmin.z), tolS = 1e-11*L;
    // the order of the points: x, then y, then z (the coordinates as they are: the same numbers on all the processes)
    auto lessP = [&](int i, int j) {
        for (int c = 0; c < 3; ++c) { const double d = xyz[3*i+c] - xyz[3*j+c]; if (d < 0) return true; if (d > 0) return false; }
        return false;
    };
    // the 4 points of each tetrahedron in this order: the computations below do not depend on the order given by TetGen
    for (int i = 0; i < nT; ++i) std::sort(&dt[4*i], &dt[4*i] + 4, lessP);
    vector<char> good(nT, 0), fat(nT, 0);// not flat; fat: |det| >= 1e-4 hmax^3 (its 4 points give its sphere)
    vector<R3> cc(nT);
    vector<double> rr(nT, 0.), vol(nT, 0.);
    for (int i = 0; i < nT; ++i)
    {
        const int *q = &dt[4*i];
        const R3 p0 = P(q[0]), a = P(q[1]) - p0, b = P(q[2]) - p0, c = P(q[3]) - p0, bc = P(q[3]) - P(q[2]), ab = b - a, ac = c - a;
        const double d = (a, (b^c));
        const double h2 = max(max(max((a, a), (b, b)), max((c, c), (bc, bc))), max((ab, ab), (ac, ac)));
        vol[i] = fabs(d);
        if (fabs(d) <= 1e-12*L*h2) continue;// flat: the rounding errors of the coordinates (1e-16 L) times hmax^2
        if (fabs(d) >= 1e-4*h2*sqrt(h2)) fat[i] = 1;
        good[i] = 1;
        R3 o = ((b^c)*(a, a) + (c^a)*(b, b) + (a^b)*(c, c))/(2.*d);
        cc[i] = p0 + o; rr[i] = sqrt((o, o));
    }
    // the tetrahedra with the same circumscribed sphere
    vector<int> uf(nT);
    for (int i = 0; i < nT; ++i) uf[i] = i;
    std::function<int(int)> root = [&](int i) { while (uf[i] != i) { uf[i] = uf[uf[i]]; i = uf[i]; } return i; };
    vector< vector<int> > vt(np);// the tetrahedra of each point
    {// 2 tetrahedra with a common vertex: the same sphere if the 4 points of one are on the sphere of the other (at
     // less than tolS: the distance of a point to the sphere of a tetrahedron close to it is known with the rounding
     // errors only, even if the center is far, not the distance between 2 centers)
        // only between fat tetrahedra: a thin one (4 points nearly on a circle, in a face between 2 polyhedra) is on
        // the spheres of the 2 polyhedra and would join them
        for (int i = 0; i < nT; ++i) for (int j = 0; j < 4; ++j) vt[dt[4*i+j]].push_back(i);
        auto onsphere = [&](int i, int j) {// the points of j on the sphere of i
            for (int l = 0; l < 4; ++l) { R3 D = P(dt[4*j+l]) - cc[i]; if (fabs(sqrt((D, D)) - rr[i]) > tolS) return false; }
            return true;
        };
        for (int i = 0; i < nT; ++i)
        {
            if (!fat[i]) continue;
            for (int l = 0; l < 4; ++l)
            {
                const vector<int> &N = vt[dt[4*i+l]];
                for (size_t q = 0; q < N.size(); ++q)
                {
                    const int j = N[q];
                    if (j <= i || !fat[j]) continue;
                    int ri = root(i), rj = root(j);
                    if (ri == rj) continue;
                    if (onsphere(i, j) || onsphere(j, i)) uf[ri] = rj;
                }
            }
        }
    }
    map< int, vector<int> > groups;
    for (int i = 0; i < nT; ++i) if (fat[i]) groups[root(i)].push_back(i);
    vector<Tet4> out;
    vector<char> keep(nT, 1);// the tetrahedra of TetGen kept as they are
    for (map< int, vector<int> >::const_iterator g = groups.begin(); g != groups.end(); ++g)
    {
        const vector<int> &M = g->second;
        if (M.size() < 2) continue;
        vector<int> V;
        double vold = 0;
        for (size_t i = 0; i < M.size(); ++i) { vold += vol[M[i]]; for (int j = 0; j < 4; ++j) V.push_back(dt[4*M[i]+j]); }
        sort(V.begin(), V.end()); V.erase(unique(V.begin(), V.end()), V.end());
        const int n = V.size();
        // the thin and flat tetrahedra with their 4 points in the polyhedron: in it too (replaced with the fat ones)
        vector<int> X;
        for (int i = 0; i < n; ++i)
        {
            const vector<int> &N = vt[V[i]];
            for (size_t q = 0; q < N.size(); ++q)
            {
                const int t = N[q];
                if (fat[t]) continue;
                bool all = true;
                for (int j = 0; j < 4 && all; ++j) if (!std::binary_search(V.begin(), V.end(), dt[4*t+j])) all = false;
                if (all) X.push_back(t);
            }
        }
        sort(X.begin(), X.end()); X.erase(unique(X.begin(), X.end()), X.end());
        for (size_t i = 0; i < X.size(); ++i) vold += vol[X[i]];
        bool ok = n > 4 && n <= 64;
        vector<Tet4> N;
        vector<int> W(V);// the points in their order (x, y, z): the faces and the triangles do not depend on the numbering
        sort(W.begin(), W.end(), lessP);
        if (ok)
        {
            double rcl = 0;// the radius of the sphere
            for (size_t i = 0; i < M.size() && rcl == 0; ++i) rcl = rr[M[i]];
            const double tolp = 1e-7*rcl;
            const int v0 = 0;// the smallest point
            // the faces of the convex hull: the planes of 3 points with all the other points on one side
            vector<unsigned long long> faces;
            vector<R3> fnrm;
            for (int i = 0; i < n && ok; ++i) for (int j = i + 1; j < n && ok; ++j) for (int k = j + 1; k < n && ok; ++k)
            {
                const unsigned long long m3 = (1ULL << i) | (1ULL << j) | (1ULL << k);
                bool known = false;
                for (size_t f = 0; f < faces.size() && !known; ++f) if ((faces[f] & m3) == m3) known = true;
                if (known) continue;
                R3 nr = (P(W[j]) - P(W[i]))^(P(W[k]) - P(W[i]));
                const double len = sqrt((nr, nr));
                if (len <= 0) continue;
                nr = nr/len;
                unsigned long long mask = m3;
                int npos = 0, nneg = 0;
                for (int l = 0; l < n; ++l)
                {
                    if (l == i || l == j || l == k) continue;
                    const double d = (nr, P(W[l]) - P(W[i]));
                    if (d > tolp) npos++; else if (d < -tolp) nneg++; else mask |= (1ULL << l);
                }
                if (npos && nneg) continue;// not a face
                if (!npos && !nneg) { ok = false; break; }// all the points in a plane
                faces.push_back(mask); fnrm.push_back(nr);
            }
            double vnew = 0;
            for (size_t f = 0; f < faces.size() && ok; ++f)
            {
                if (faces[f] & (1ULL << v0)) continue;
                vector<int> F;
                for (int l = 0; l < n; ++l) if (faces[f] & (1ULL << l)) F.push_back(l);
                const int m = F.size();
                // the polygon in order around its center
                R3 C(0., 0., 0.);
                for (int l = 0; l < m; ++l) C += P(W[F[l]]);
                C = C/double(m);
                R3 e1 = P(W[F[0]]) - C;
                e1 = e1/sqrt((e1, e1));
                const R3 e2 = fnrm[f]^e1;
                vector< pair<double, int> > ang(m);
                for (int l = 0; l < m; ++l) { R3 D = P(W[F[l]]) - C; ang[l] = make_pair(atan2((D, e2), (D, e1)), F[l]); }
                sort(ang.begin(), ang.end());
                int f0 = 0;
                for (int l = 1; l < m; ++l) if (lessP(W[ang[l].second], W[ang[f0].second])) f0 = l;
                for (int l = 1; l + 1 < m; ++l)
                {
                    Tet4 T = {{W[v0], W[ang[f0].second], W[ang[(f0+l)%m].second], W[ang[(f0+l+1)%m].second]}};
                    double d = det(P(T[0]), P(T[1]), P(T[2]), P(T[3]));
                    if (d < 0) { swap(T[1], T[2]); d = -d; }
                    vnew += d;
                    N.push_back(T);
                }
            }
            if (ok && fabs(vnew - vold) > 1e-6*vold) ok = false;
        }
        if (!ok) { if (n > 4) nfail++; continue; }
        ncl++;
        for (size_t i = 0; i < M.size(); ++i) keep[M[i]] = 0;
        for (size_t i = 0; i < X.size(); ++i) keep[X[i]] = 0;
        for (size_t i = 0; i < N.size(); ++i) out.push_back(N[i]);
    }
    vector<int> dt2;
    dt2.reserve(dt.size());
    for (int i = 0; i < nT; ++i) if (keep[i]) for (int j = 0; j < 4; ++j) dt2.push_back(dt[4*i+j]);
    for (size_t i = 0; i < out.size(); ++i) for (int j = 0; j < 4; ++j) dt2.push_back(out[i][j]);
    dt.swap(dt2);
}

// is the point Q in the mesh Th (in one of its tetrahedra, up to 1e-10 in barycentric coordinates) ? the tetrahedra of
// each cell of a regular grid (built at the first call), then the 4 barycentric coordinates: the answer does not
// depend on the numbering (Th.Find walks from a tetrahedron to the next one and may say "outside" for a point inside)
struct PointInMesh3
{
    const Mesh3 &Th;
    R3 lo, hi;
    int n[3];
    double h[3];
    vector< vector<int> > cells;
    bool built;
    PointInMesh3(const Mesh3 &T) : Th(T), built(false) {}
    void build()
    {
        built = true;
        lo = hi = R3(Th(0));
        for (int i = 1; i < Th.nv; ++i)
        {
            const R3 Q = Th(i);
            lo.x = min(lo.x, Q.x); lo.y = min(lo.y, Q.y); lo.z = min(lo.z, Q.z);
            hi.x = max(hi.x, Q.x); hi.y = max(hi.y, Q.y); hi.z = max(hi.z, Q.z);
        }
        const double d[3] = {hi.x - lo.x, hi.y - lo.y, hi.z - lo.z}, dm = max(max(d[0], d[1]), d[2]);
        const double hc = dm/max(1., pow(double(Th.nt), 1./3.));// about one tetrahedron per cell on a cubic domain
        for (int c = 0; c < 3; ++c) { n[c] = max(1, min(200, int(d[c]/hc))); h[c] = max(d[c], 1e-30*dm + 1e-300)/n[c]; }
        cells.resize(size_t(n[0])*n[1]*n[2]);
        for (int k = 0; k < Th.nt; ++k)
        {
            int a[3], b[3];
            for (int c = 0; c < 3; ++c)
            {
                double mn = 1e300, mx = -1e300;
                for (int j = 0; j < 4; ++j) { const R3 Q = Th[k][j]; const double v = c == 0 ? Q.x : (c == 1 ? Q.y : Q.z); mn = min(mn, v); mx = max(mx, v); }
                const double l0 = c == 0 ? lo.x : (c == 1 ? lo.y : lo.z);
                a[c] = max(0, min(n[c] - 1, int((mn - l0)/h[c] - 1e-6))); b[c] = max(0, min(n[c] - 1, int((mx - l0)/h[c] + 1e-6)));
            }
            for (int i = a[0]; i <= b[0]; ++i) for (int j = a[1]; j <= b[1]; ++j) for (int l = a[2]; l <= b[2]; ++l)
                cells[(size_t(i)*n[1] + j)*n[2] + l].push_back(k);
        }
    }
    bool inside(const R3 &Q)
    {
        if (!built) build();
        const double q[3] = {Q.x, Q.y, Q.z}, l0[3] = {lo.x, lo.y, lo.z};
        int ic[3];
        for (int c = 0; c < 3; ++c)
        {
            const double t = (q[c] - l0[c])/h[c];
            if (t < -1e-6 || t > n[c] + 1e-6) return false;
            ic[c] = max(0, min(n[c] - 1, int(t)));
        }
        const vector<int> &C = cells[(size_t(ic[0])*n[1] + ic[1])*n[2] + ic[2]];
        for (size_t i = 0; i < C.size(); ++i)
        {
            const int k = C[i];
            const R3 A = Th[k][0], B = Th[k][1], Cc = Th[k][2], D = Th[k][3];
            const double v = det(A, B, Cc, D), eps = -1e-10*fabs(v);
            const double l[4] = {det(Q, B, Cc, D), det(A, Q, Cc, D), det(A, B, Q, D), det(A, B, Cc, Q)};
            bool in = true;
            for (int j = 0; j < 4 && in; ++j) if ((v > 0 ? l[j] : -l[j]) < eps) in = false;
            if (in) return true;
        }
        return false;
    }
};

// 2) the Delaunay triangulation (TetGen, by the plugin tetgen: ffDelaunay3d) of the barycenters (0..nt-1) and of the
// vertices of the border of Th, made independent of the numbering (CanonicalCospherical: the points on a same sphere,
// no flat tetrahedron left); kept: the tetrahedra with their 4 vertices among the barycenters, their center in Th (Th
// not convex). A flat tetrahedron still there (none in the tests) is removed by edge removal (RemoveFlatTets). A
// barycenter in no tetrahedron: the vertices of the border of its Delaunay tetrahedra are removed from the points and
// the triangulation is done again. The border: the faces of one tetrahedron (not the ones of a flat tetrahedron
// removed, inside)
static Mesh3 *DelaunayBarycenterMesh3(const Mesh3 &Th)
{
    const int nt = Th.nt, nv = Th.nv;
    typedef std::array<int, 3> Tri;
    vector<R3> G(nt);
    for (int k = 0; k < nt; ++k)
    {// the 4 vertices added in a fixed order (x, then y, then z): the same numbers whatever the numbering of Th
        R3 q[4] = {R3(Th[k][0]), R3(Th[k][1]), R3(Th[k][2]), R3(Th[k][3])};
        std::sort(q, q + 4, [](const R3 &A, const R3 &B) { return A.x != B.x ? A.x < B.x : (A.y != B.y ? A.y < B.y : A.z < B.z); });
        G[k] = ((q[0] + q[1]) + (q[2] + q[3]))/4.;
    }
    vector< vector<int> > bf(nv);// the border triangles of each vertex
    KN<int> bv(nv); bv = -1;
    int nb = 0;
    for (int i = 0; i < Th.nbe; ++i)
        for (int j = 0; j < 3; ++j) { int w = Th(Th.be(i)[j]); bf[w].push_back(i); if (bv[w] < 0) bv[w] = nt + nb++; }
    static const int nvface[4][3] = {{3,2,1}, {0,2,3}, {3,1,0}, {0,1,2}};
    static const int nvedge[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
    vector<bool> active(nv, true);// the vertices of the border of Th in the triangulation
    PointInMesh3 pim(Th);
    vector< std::array<int, 4> > tets;
    vector< std::array<int, 4> > flat;// the flat tetrahedra removed
    int nremoved = 0;
    for (int iter = 0; ; ++iter)
    {
        vector<int> bpt;// the vertices of the border in the triangulation: the points nt, nt+1, ...
        for (int w = 0; w < nv; ++w) if (bv[w] >= 0 && active[w]) bpt.push_back(w);
        const int np = nt + bpt.size();
        vector<double> xyz(3*np);
        for (int k = 0; k < nt; ++k) { xyz[3*k] = G[k].x; xyz[3*k+1] = G[k].y; xyz[3*k+2] = G[k].z; }
        for (size_t q = 0; q < bpt.size(); ++q)
        { const int p = nt + q, w = bpt[q]; xyz[3*p] = Th(w).x; xyz[3*p+1] = Th(w).y; xyz[3*p+2] = Th(w).z; }
        vector<int> dt;// the 4 vertices of the tetrahedra
        if (ffDelaunay3d(np, &xyz[0], dt) != np)
            ExecError("barycentermesh: the Delaunay triangulation (TetGen) changed the points");
        long ncl = 0, nclfail = 0;
        CanonicalCospherical(np, &xyz[0], dt, ncl, nclfail);// independent of the numbering, no flat tetrahedron
        if (nclfail && verbosity)
            cout << "  barycentermesh: warning, " << nclfail << " polyhedra of points on a sphere left as TetGen cut them (Th1"
                 << " may depend on the numbering there)" << endl;
        const int ndt = dt.size()/4;
        // the tetrahedra between barycenters, in Th (the center and the middles of the 6 edges in Th: Th not convex)
        vector< std::array<int, 4> > cand;
        vector<double> vol;
        double vsum = 0;
        for (int i = 0; i < ndt; ++i)
        {
            const int *q = &dt[4*i];
            if (q[0] >= nt || q[1] >= nt || q[2] >= nt || q[3] >= nt) continue;// a vertex on the border of Th
            R3 Phat;
            bool outside;
            // Th.Find first (fast); "outside" is checked without it (PointInMesh3)
            auto out = [&](const R3 &Q) { Th.Find(Q, Phat, outside); if (outside) outside = !pim.inside(Q); return outside; };
            out((G[q[0]] + G[q[1]] + G[q[2]] + G[q[3]])/4.);
            for (int e = 0; e < 6 && !outside; ++e) out((G[q[nvedge[e][0]]] + G[q[nvedge[e][1]]])/2.);
            if (outside) continue;
            std::array<int, 4> T = {{q[0], q[1], q[2], q[3]}};
            double d = det(G[T[0]], G[T[1]], G[T[2]], G[T[3]]);
            if (d < 0) { swap(T[1], T[2]); d = -d; }
            cand.push_back(T); vol.push_back(d); vsum += d;
        }
        tets = cand; flat.clear();
        KN<int> used(nt); used = 0;
        double vflat = 0;// 1e-12 L, L the size of the bounding box of the points (as CanonicalCospherical)
        {
            double lo[3] = {xyz[0], xyz[1], xyz[2]}, hi[3] = {xyz[0], xyz[1], xyz[2]};
            for (int p = 1; p < np; ++p) for (int c = 0; c < 3; ++c) { lo[c] = min(lo[c], xyz[3*p+c]); hi[c] = max(hi[c], xyz[3*p+c]); }
            vflat = 1e-12*max(max(hi[0] - lo[0], hi[1] - lo[1]), hi[2] - lo[2]);
        }
        long nflip = 0;
        RemoveFlatTets(G, tets, vflat, flat, nflip);
        for (size_t i = 0; i < tets.size(); ++i) for (int j = 0; j < 4; ++j) used[tets[i][j]]++;
        // a barycenter in no tetrahedron (all its tetrahedra with a vertex of the border): these vertices of the
        // border removed from the triangulation, which is done again
        int nlost = 0, first = -1, nrem = 0;
        for (int k = 0; k < nt; ++k) if (used[k] == 0) { nlost++; if (first < 0) first = k; }
        if (nlost)
            for (int i = 0; i < ndt; ++i)
            {
                const int *q = &dt[4*i];
                bool lost = false;
                for (int j = 0; j < 4; ++j) if (q[j] < nt && used[q[j]] == 0) lost = true;
                if (!lost) continue;
                for (int j = 0; j < 4; ++j) if (q[j] >= nt && active[bpt[q[j] - nt]]) { active[bpt[q[j] - nt]] = false; nrem++; }
            }
        nremoved += nrem;
        if (verbosity > 1)
            cout << "  barycentermesh (3d, Delaunay " << iter << "): " << nt << " vertices, " << tets.size() << " tetrahedra, "
                 << ncl << " polyhedra of points on a sphere cut again (" << nclfail << " not), "
                 << nflip << " flat tetrahedra removed by edge removal, " << flat.size() << " simply removed, " << bpt.size()
                 << " vertices of the border, "
                 << nlost << " barycenters in no tetrahedron" << endl;
        if (nlost == 0) break;
        if (nrem == 0 || iter > 50)
        {
            cerr << "  barycentermesh: the barycenter (" << G[first].x << ", " << G[first].y << ", " << G[first].z
                 << ") of the tetrahedron " << first << " of Th is in no tetrahedron of Th1 (" << nlost << " barycenters)" << endl;
            ExecError("barycentermesh: a barycenter in no tetrahedron of Th1");
        }
    }
    map< Tri, pair<int, Tri> > faces;
    for (size_t i = 0; i < tets.size(); ++i)
        for (int f = 0; f < 4; ++f)
        {
            Tri T = {{tets[i][nvface[f][0]], tets[i][nvface[f][1]], tets[i][nvface[f][2]]}}, key = T;
            sort(key.begin(), key.end());
            pair<int, Tri> &F = faces[key];
            F.first++; F.second = T;
        }
    // a flat tetrahedron removed between 4 tetrahedra kept: its 4 faces are inside Th1, not on the border
    int ninside = 0;
    for (size_t i = 0; i < flat.size(); ++i)
    {
        Tri key[4];
        bool inside = true;
        for (int f = 0; f < 4; ++f)
        {
            Tri T = {{flat[i][nvface[f][0]], flat[i][nvface[f][1]], flat[i][nvface[f][2]]}};
            sort(T.begin(), T.end()); key[f] = T;
            map< Tri, pair<int, Tri> >::const_iterator F = faces.find(T);
            if (F == faces.end() || F->second.first != 1) inside = false;
        }
        if (inside) { ninside++; for (int f = 0; f < 4; ++f) faces[key[f]].first = -1; }
    }
    if (ninside && verbosity)
        cout << "  barycentermesh: warning, " << ninside << " flat tetrahedra inside Th1 simply removed (the P1 functions"
             << " are not continuous across them)" << endl;
    int nbe1 = 0;
    for (map< Tri, pair<int, Tri> >::iterator F = faces.begin(); F != faces.end(); ++F) if (F->second.first == 1) nbe1++;
    Vertex3 *v = new Vertex3[nt];
    for (int k = 0; k < nt; ++k) { v[k].x = G[k].x; v[k].y = G[k].y; v[k].z = G[k].z; v[k].lab = 0; }
    Tet *t = new Tet[tets.size()];
    for (size_t i = 0; i < tets.size(); ++i) { int iv[4] = {tets[i][0], tets[i][1], tets[i][2], tets[i][3]}; t[i].set(v, iv, 0); }
    Triangle3 *b = new Triangle3[nbe1];
    nbe1 = 0;
    for (map< Tri, pair<int, Tri> >::const_iterator F = faces.begin(); F != faces.end(); ++F)
    {
        if (F->second.first != 1) continue;
        int k3[3] = {F->first[0], F->first[1], F->first[2]};
        long lab = NearestBorderLabel(Th, bf, k3, (G[k3[0]] + G[k3[1]] + G[k3[2]])/3.);
        int iv[3] = {F->second.second[0], F->second.second[1], F->second.second[2]};
        b[nbe1++].set(v, iv, lab);
    }
    return new Mesh3(nt, (int) tets.size(), nbe1, v, t, b);
}

// the Delaunay version with the border of Th (barycentermesh(Th), addborder=1, the default): the points are the
// barycenters (0..nt-1) and the vertices of the border of Th (nt, ...: in the order of their numbers in Th); all the
// tetrahedra of the Delaunay triangulation in Th (their center in Th) which are not flat (4 points of the border in a
// plane) are kept, so Th1 covers Th; the border of Th1: the faces of one tetrahedron, with the label of the nearest
// border triangle of Th (the border of Th is not imposed to TetGen: on a plane part of the border the triangles can be
// cut by the other diagonal, on a curved part Th1 follows the border vertices)
static Mesh3 *DelaunayBarycenterMesh3Border(const Mesh3 &Th)
{
    const int nt = Th.nt, nv = Th.nv;
    typedef std::array<int, 3> Tri;
    vector<R3> P(nt);
    for (int k = 0; k < nt; ++k)
    {// the 4 vertices added in a fixed order (x, then y, then z): the same numbers whatever the numbering of Th
        R3 q[4] = {R3(Th[k][0]), R3(Th[k][1]), R3(Th[k][2]), R3(Th[k][3])};
        std::sort(q, q + 4, [](const R3 &A, const R3 &B) { return A.x != B.x ? A.x < B.x : (A.y != B.y ? A.y < B.y : A.z < B.z); });
        P[k] = ((q[0] + q[1]) + (q[2] + q[3]))/4.;
    }
    vector<bool> isb(nv, false);
    for (int i = 0; i < Th.nbe; ++i) for (int j = 0; j < 3; ++j) isb[Th(Th.be(i)[j])] = true;
    vector<int> bpt;
    for (int w = 0; w < nv; ++w) if (isb[w]) { bpt.push_back(w); P.push_back(R3(Th(w).x, Th(w).y, Th(w).z)); }
    const int np = P.size();
    vector<double> xyz(3*np);
    for (int p = 0; p < np; ++p) { xyz[3*p] = P[p].x; xyz[3*p+1] = P[p].y; xyz[3*p+2] = P[p].z; }
    vector<int> dt;
    if (ffDelaunay3d(np, &xyz[0], dt) != np)
        ExecError("barycentermesh: the Delaunay triangulation (TetGen) changed the points");
    long ncl = 0, nclfail = 0;
    CanonicalCospherical(np, &xyz[0], dt, ncl, nclfail);
    if (nclfail && verbosity)
        cout << "  barycentermesh: warning, " << nclfail << " polyhedra of points on a sphere left as TetGen cut them" << endl;
    double L = 0;
    {
        double lo[3] = {xyz[0], xyz[1], xyz[2]}, hi[3] = {xyz[0], xyz[1], xyz[2]};
        for (int p = 1; p < np; ++p) for (int c = 0; c < 3; ++c) { lo[c] = min(lo[c], xyz[3*p+c]); hi[c] = max(hi[c], xyz[3*p+c]); }
        L = max(max(hi[0] - lo[0], hi[1] - lo[1]), hi[2] - lo[2]);
    }
    static const int nvface[4][3] = {{3,2,1}, {0,2,3}, {3,1,0}, {0,1,2}};
    static const int nvedge[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
    PointInMesh3 pim(Th);
    vector< std::array<int, 4> > tets;
    KN<int> used(nt); used = 0;
    const int ndt = dt.size()/4;
    int nflat = 0;
    for (int i = 0; i < ndt; ++i)
    {
        std::array<int, 4> T = {{dt[4*i], dt[4*i+1], dt[4*i+2], dt[4*i+3]}};
        double d = det(P[T[0]], P[T[1]], P[T[2]], P[T[3]]), hmax = 0;
        for (int e = 0; e < 6; ++e) { R3 E = P[T[nvedge[e][0]]] - P[T[nvedge[e][1]]]; hmax = max(hmax, sqrt((E, E))); }
        if (fabs(d) <= 1e-12*L*hmax*hmax) { nflat++; continue; }// flat: 4 points of the border in a plane
        if (d < 0) swap(T[1], T[2]);
        R3 C = (P[T[0]] + P[T[1]] + P[T[2]] + P[T[3]])/4., Phat;
        bool outside;
        Th.Find(C, Phat, outside);
        if (outside && !pim.inside(C)) continue;// out of Th (Th not convex)
        tets.push_back(T);
        for (int j = 0; j < 4; ++j) if (T[j] < nt) used[T[j]]++;
    }
    for (int k = 0; k < nt; ++k)
        if (used[k] == 0) ExecError("barycentermesh: a barycenter in no tetrahedron of Th1");
    map< Tri, pair<int, Tri> > faces;
    for (size_t i = 0; i < tets.size(); ++i)
        for (int f = 0; f < 4; ++f)
        {
            Tri T = {{tets[i][nvface[f][0]], tets[i][nvface[f][1]], tets[i][nvface[f][2]]}}, key = T;
            sort(key.begin(), key.end());
            pair<int, Tri> &F = faces[key];
            F.first++; F.second = T;
        }
    vector< vector<int> > bf(nv);// the border triangles of each vertex of Th
    for (int i = 0; i < Th.nbe; ++i) for (int j = 0; j < 3; ++j) bf[Th(Th.be(i)[j])].push_back(i);
    int nbe1 = 0;
    for (map< Tri, pair<int, Tri> >::const_iterator F = faces.begin(); F != faces.end(); ++F) if (F->second.first == 1) nbe1++;
    Vertex3 *v = new Vertex3[np];
    for (int p = 0; p < np; ++p) { v[p].x = P[p].x; v[p].y = P[p].y; v[p].z = P[p].z; v[p].lab = p < nt ? 0 : Th(bpt[p-nt]).lab; }
    Tet *t = new Tet[tets.size()];
    for (size_t i = 0; i < tets.size(); ++i) { int iv[4] = {tets[i][0], tets[i][1], tets[i][2], tets[i][3]}; t[i].set(v, iv, 0); }
    Triangle3 *b = new Triangle3[nbe1];
    nbe1 = 0;
    int ninner = 0;
    for (map< Tri, pair<int, Tri> >::const_iterator F = faces.begin(); F != faces.end(); ++F)
    {
        if (F->second.first != 1) continue;
        R3 M = (P[F->first[0]] + P[F->first[1]] + P[F->first[2]])/3.;
        // the label of the nearest border triangle of Th, among the ones of the border vertices of the face
        double dmin = 1e300; long lab = 0;
        for (int j = 0; j < 3; ++j)
        {
            if (F->first[j] < nt) { ninner++; continue; }
            const vector<int> &B = bf[bpt[F->first[j] - nt]];
            for (size_t q = 0; q < B.size(); ++q)
            {
                const Mesh3::BorderElement &E = Th.be(B[q]);
                R3 D = (R3(E[0]) + R3(E[1]) + R3(E[2]))/3. - M;
                double d = (D, D);
                if (d < dmin) { dmin = d; lab = E.lab; }
            }
        }
        if (dmin == 1e300)
            for (int i = 0; i < Th.nbe; ++i)
            {
                const Mesh3::BorderElement &E = Th.be(i);
                R3 D = (R3(E[0]) + R3(E[1]) + R3(E[2]))/3. - M;
                double d = (D, D);
                if (d < dmin) { dmin = d; lab = E.lab; }
            }
        int iv[3] = {F->second.second[0], F->second.second[1], F->second.second[2]};
        b[nbe1++].set(v, iv, lab);
    }
    if (ninner && verbosity)
        cout << "  barycentermesh: warning, " << ninner << " barycenters on the border of Th1 (Th1 does not cover Th there)" << endl;
    if (verbosity > 1)
        cout << "  barycentermesh (3d, with the border): " << np << " vertices (" << nt << " barycenters), " << tets.size()
             << " tetrahedra, " << nbe1 << " border triangles, " << nflat << " flat tetrahedra of the border removed" << endl;
    return new Mesh3(np, (int) tets.size(), nbe1, v, t, b);
}

// the number of tetrahedra of Th with 2 faces or more on the border
// an internal border face (2 tetrahedra): an interface between 2 regions, or an old interface between 2 processes
// kept in a local mesh (label -111111); not on the border of the domain
static bool InternalBorderFace(const Mesh3 &Th, int i)
{
    int f, k = Th.BoundaryElement(i, f), ff = f, kk = Th.ElementAdj(k, ff);
    return kk >= 0 && kk != k;
}

static int NbTetsTwoBorderFaces(const Mesh3 &Th, KN<int> &nbf)
{
    nbf.resize(Th.nt); nbf = 0;
    for (int i = 0; i < Th.nbe; ++i) { if (InternalBorderFace(Th, i)) continue; int f, k = Th.BoundaryElement(i, f); nbf[k]++; }
    int n = 0;
    for (int k = 0; k < Th.nt; ++k) if (nbf[k] >= 2) n++;
    return n;
}

// splitpbface(Th): the 3D version of buildmesh(..., splitpbedge=1), no tetrahedron with 2 faces on the border: each
// tetrahedron with 2 faces or more on the border is cut in 4 by its barycenter (a new vertex, label 0; the 4
// tetrahedra: one face of the tetrahedron each, its label); the other tetrahedra and the border are not changed
const Mesh3 *SplitPbFace(const Mesh3 *const &pTh)
{
    ffassert(pTh);
    const Mesh3 &Th = *pTh;
    KN<int> nbf;
    const int ns = NbTetsTwoBorderFaces(Th, nbf), nv = Th.nv + ns, nt = Th.nt + 3*ns;
    Vertex3 *v = new Vertex3[nv];
    for (int i = 0; i < Th.nv; ++i) { v[i].x = Th(i).x; v[i].y = Th(i).y; v[i].z = Th(i).z; v[i].lab = Th(i).lab; }
    Tet *t = new Tet[nt];
    int it = 0, iv = Th.nv;
    for (int k = 0; k < Th.nt; ++k)
    {
        int q[4] = {(int) Th(k, 0), (int) Th(k, 1), (int) Th(k, 2), (int) Th(k, 3)};
        if (nbf[k] < 2) { t[it++].set(v, q, Th[k].lab); continue; }
        R3 G = (R3(Th[k][0]) + R3(Th[k][1]) + R3(Th[k][2]) + R3(Th[k][3]))/4.;
        v[iv].x = G.x; v[iv].y = G.y; v[iv].z = G.z; v[iv].lab = 0;
        for (int f = 0; f < 4; ++f) { int p[4] = {q[0], q[1], q[2], q[3]}; p[f] = iv; t[it++].set(v, p, Th[k].lab); }
        iv++;
    }
    Triangle3 *b = new Triangle3[Th.nbe];
    for (int i = 0; i < Th.nbe; ++i)
    {
        const Mesh3::BorderElement &B = Th.be(i);
        int p[3] = {(int) Th(B[0]), (int) Th(B[1]), (int) Th(B[2])};
        b[i].set(v, p, B.lab);
    }
    if (verbosity > 1) cout << "  splitpbface: " << ns << " tetrahedra with 2 faces or more on the border cut in 4" << endl;
    Mesh3 *pTh2 = new Mesh3(nv, nt, Th.nbe, v, t, b);
    pTh2->BuildGTree();
    return pTh2;
}

const Mesh3 *BarycenterMesh3(const Mesh3 *const &pTh0, const long &method, bool border)
{
    ffassert(pTh0);
    // the internal border faces are ignored (as the internal border edges in 2D): the same mesh without them
    const Mesh3 *pTh = pTh0;
    Mesh3 *pThc = 0;
    {
        const Mesh3 &Th = *pTh0;
        int ni = 0;
        for (int i = 0; i < Th.nbe; ++i) if (InternalBorderFace(Th, i)) ni++;
        if (ni)
        {
            Vertex3 *v = new Vertex3[Th.nv];
            for (int i = 0; i < Th.nv; ++i) { v[i].x = Th(i).x; v[i].y = Th(i).y; v[i].z = Th(i).z; v[i].lab = Th(i).lab; }
            Tet *t = new Tet[Th.nt];
            for (int k = 0; k < Th.nt; ++k) { int q[4] = {(int) Th(k, 0), (int) Th(k, 1), (int) Th(k, 2), (int) Th(k, 3)}; t[k].set(v, q, Th[k].lab); }
            Triangle3 *b = new Triangle3[Th.nbe - ni];
            int nb = 0;
            for (int i = 0; i < Th.nbe; ++i)
            {
                if (InternalBorderFace(Th, i)) continue;
                const Mesh3::BorderElement &B = Th.be(i);
                int p[3] = {(int) Th(B[0]), (int) Th(B[1]), (int) Th(B[2])};
                b[nb++].set(v, p, B.lab);
            }
            pThc = new Mesh3(Th.nv, Th.nt, nb, v, t, b);
            pTh = pThc;
        }
    }
    Mesh3 *pTh1 = 0;
    // the default (method 0) is the Delaunay version: it does not depend on the numbering of Th (the dual cells do)
    if (method == 1) pTh1 = DualCellsBarycenterMesh3(*pTh);
    if (!pTh1 && method == 1) ExecError("barycentermesh: the dual cells are not all cut in tetrahedra of positive volume (method 1)");
    if (!pTh1)
    {
        // the condition of the Delaunay version (the dual cells do not need it)
        KN<int> nbf;
        const int n2 = NbTetsTwoBorderFaces(*pTh, nbf);
        if (n2 && verbosity)
            cout << "  barycentermesh: warning, " << n2 << " tetrahedra of Th with 2 faces or more on the border (Th = splitpbface(Th))" << endl;
        // the Delaunay triangulation of TetGen: in the plugin tetgen (it gives ffDelaunay3d when it is loaded), loaded
        // here if the script did not
        if (!ffDelaunay3d) load("tetgen");
        if (!ffDelaunay3d) ExecError("barycentermesh: this mesh needs the Delaunay triangulation of the plugin tetgen (not found)");
        pTh1 = border ? DelaunayBarycenterMesh3Border(*pTh) : DelaunayBarycenterMesh3(*pTh);
    }
    pTh1->BuildGTree();
    if (pThc) pThc->destroy();
    return pTh1;
}
const Mesh3 *BarycenterMesh3(const Mesh3 *const &pTh0, const long &method) { return BarycenterMesh3(pTh0, method, false); }
const Mesh3 *BarycenterMesh3(const Mesh3 *const &pTh) { return BarycenterMesh3(pTh, 0L, false); }

// barycentermesh(Th, owned=D[]): the part of Th1 = barycentermesh(Th) of a process (the parallel scripts with the two
//   meshes: Th the local mesh with its overlap, D[] (P0 on Th, the partition of unity of a P0 Mat) 1 on the cells of
//   the process). An element of Th1 joins the barycenters of cells which can belong to several processes: it is
//   given to the process of the cell of its smallest vertex (x, then y, then z, with a tolerance on the equal
//   coordinates): the same choice on all the processes without any communication, so the parts of the processes
//   are a partition of the mesh of the barycenters of the whole mesh. The result: the elements of the process,
//   their vertices (renumbered: no longer the vertex i = the cell i), the border elements of Th1 on them with their
//   labels and the new border (between an element kept and one which is not) with the label -111111, as
//   trunc(Th1, keep > 0.5, label=-111111).
static const Mesh *OwnedPart(const Mesh *pTh1, const KN<double> &owned, const Mesh *pTh)
{
    const Mesh &Th1 = *pTh1;
    const int nc = owned.N();// the vertices 0..nc-1: the cells of Th; the other ones (addborder=1): the border of Th
    if (nc != pTh->nt || nc > Th1.nv) ExecError("barycentermesh: owned= must have one value by cell of Th (P0 on Th)");
    R2 Pn, Px;
    Th1.BoundingBox(Pn, Px);
    const double tol = 1e-10*max(Px.x - Pn.x, Px.y - Pn.y);
    vector<int> kept;
    for (int k = 0; k < Th1.nt; ++k)
    {
        int im = -1;// the smallest vertex among the barycenters
        for (int j = 0; j < 3; ++j)
        {
            int iv = Th1(k, j);
            if (iv >= nc) continue;// a vertex of the border of Th: no cell
            if (im < 0) { im = iv; continue; }
            double dx = Th1(iv).x - Th1(im).x;
            if (dx < -tol || (dx <= tol && Th1(iv).y < Th1(im).y)) im = iv;
        }
        if (im < 0)// 3 vertices on the border: the cell of Th of the barycenter of the triangle
        {
            R2 G = (R2(Th1[k][0]) + R2(Th1[k][1]) + R2(Th1[k][2]))/3., Phat;
            bool outside;
            const Mesh::Triangle *K = pTh->Find(G, Phat, outside);
            im = (*pTh)(K);
        }
        if (owned[im] > 0.5) kept.push_back(k);
    }
    if (kept.empty()) ExecError("barycentermesh: no element of Th1 for this process (owned=)");
    vector<int> nn(Th1.nv, -1);
    for (size_t q = 0; q < kept.size(); ++q) for (int j = 0; j < 3; ++j) nn[Th1(kept[q], j)] = 0;
    int nv = 0;
    for (int i = 0; i < Th1.nv; ++i) if (nn[i] == 0) nn[i] = nv++;
    Mesh::Vertex *v = new Mesh::Vertex[nv];
    for (int i = 0; i < Th1.nv; ++i) if (nn[i] >= 0) { v[nn[i]].x = Th1(i).x; v[nn[i]].y = Th1(i).y; v[nn[i]].lab = Th1(i).lab; }
    map< pair<int,int>, long > blab;// the labels of the border edges of Th1
    for (int i = 0; i < Th1.neb; ++i)
    {
        int a = Th1(Th1.bedges[i][0]), b = Th1(Th1.bedges[i][1]);
        blab[make_pair(min(a,b), max(a,b))] = Th1.bedges[i].lab;
    }
    const int nt = kept.size();
    Mesh::Triangle *t = new Mesh::Triangle[nt];
    map< pair<int,int>, int > edges;// the number of kept triangles of each edge (old numbers)
    map< pair<int,int>, pair<int,int> > oriented;// the edge oriented as in its triangle
    for (int q = 0; q < nt; ++q)
    {
        int iv[3] = {(int) Th1(kept[q], 0), (int) Th1(kept[q], 1), (int) Th1(kept[q], 2)};
        t[q].set(v, nn[iv[0]], nn[iv[1]], nn[iv[2]], Th1[kept[q]].lab);
        for (int e = 0; e < 3; ++e)
        {
            int a = iv[(e+1)%3], b = iv[(e+2)%3];
            pair<int,int> ab = make_pair(min(a,b), max(a,b));
            edges[ab]++; oriented[ab] = make_pair(a, b);
        }
    }
    int nbe = 0;
    for (map< pair<int,int>, int >::const_iterator e = edges.begin(); e != edges.end(); ++e) if (e->second == 1) nbe++;
    Mesh::BorderElement *be = new Mesh::BorderElement[nbe];
    nbe = 0;
    for (map< pair<int,int>, int >::const_iterator e = edges.begin(); e != edges.end(); ++e)
        if (e->second == 1)
        {
            map< pair<int,int>, long >::const_iterator l = blab.find(e->first);
            const long lab = l != blab.end() ? l->second : -111111;// the border of Th1, or a new border
            be[nbe++] = Mesh::BorderElement(v, nn[oriented[e->first].first], nn[oriented[e->first].second], lab);
        }
    Mesh *p = new Mesh(nv, nt, nbe, v, t, be);
    p->MakeQuadTree();
    return p;
}

static const MeshL *OwnedPart(const MeshL *, const KN<double> &, const MeshL *)
{
    ExecError("barycentermesh: owned= is for mesh and mesh3");
    return 0;
}
static const Mesh3 *OwnedPart(const Mesh3 *pTh1, const KN<double> &owned, const Mesh3 *pTh)
{
    const Mesh3 &Th1 = *pTh1;
    const int nc = owned.N();// the vertices 0..nc-1: the cells of Th; the other ones: the border of Th
    if (nc != pTh->nt || nc > Th1.nv) ExecError("barycentermesh: owned= must have one value by cell of Th (P0 on Th)");
    R3 Pn(1e300, 1e300, 1e300), Px(-1e300, -1e300, -1e300);
    for (int i = 0; i < Th1.nv; ++i)
    {
        Pn.x = min(Pn.x, Th1(i).x); Pn.y = min(Pn.y, Th1(i).y); Pn.z = min(Pn.z, Th1(i).z);
        Px.x = max(Px.x, Th1(i).x); Px.y = max(Px.y, Th1(i).y); Px.z = max(Px.z, Th1(i).z);
    }
    const double tol = 1e-10*max(Px.x - Pn.x, max(Px.y - Pn.y, Px.z - Pn.z));
    vector<int> kept;
    for (int k = 0; k < Th1.nt; ++k)
    {
        int im = -1;// the smallest vertex among the barycenters
        for (int j = 0; j < 4; ++j)
        {
            int iv = Th1(k, j);
            if (iv >= nc) continue;// a vertex of the border of Th: no cell
            if (im < 0) { im = iv; continue; }
            double dx = Th1(iv).x - Th1(im).x, dy = Th1(iv).y - Th1(im).y;
            if (dx < -tol || (dx <= tol && (dy < -tol || (dy <= tol && Th1(iv).z < Th1(im).z)))) im = iv;
        }
        if (im < 0)// 4 vertices on the border: the cell of Th of the center of the tetrahedron
        {
            R3 C = ((R3(Th1[k][0]) + R3(Th1[k][1])) + (R3(Th1[k][2]) + R3(Th1[k][3])))/4., Phat;
            bool outside;
            const Tet *K = pTh->Find(C, Phat, outside);
            if (!K) continue;
            im = (*pTh)(K);
        }
        if (owned[im] > 0.5) kept.push_back(k);
    }
    if (kept.empty()) ExecError("barycentermesh: no element of Th1 for this process (owned=)");
    vector<int> nn(Th1.nv, -1);
    for (size_t q = 0; q < kept.size(); ++q) for (int j = 0; j < 4; ++j) nn[Th1(kept[q], j)] = 0;
    int nv = 0;
    for (int i = 0; i < Th1.nv; ++i) if (nn[i] == 0) nn[i] = nv++;
    Vertex3 *v = new Vertex3[nv];
    for (int i = 0; i < Th1.nv; ++i) if (nn[i] >= 0) { v[nn[i]].x = Th1(i).x; v[nn[i]].y = Th1(i).y; v[nn[i]].z = Th1(i).z; v[nn[i]].lab = Th1(i).lab; }
    typedef std::array<int, 3> Face;
    map< Face, long > blab;// the labels of the border faces of Th1
    for (int i = 0; i < Th1.nbe; ++i)
    {
        const Mesh3::BorderElement &B = Th1.be(i);
        Face f = {(int) Th1(B[0]), (int) Th1(B[1]), (int) Th1(B[2])};
        std::sort(f.begin(), f.end());
        blab[f] = B.lab;
    }
    const int nt = kept.size();
    Tet *t = new Tet[nt];
    map< Face, int > faces;// the number of kept tetrahedra of each face (old numbers)
    map< Face, Face > oriented;// the face oriented as in its tetrahedron (outward)
    for (int q = 0; q < nt; ++q)
    {
        int iv[4] = {(int) Th1(kept[q], 0), (int) Th1(kept[q], 1), (int) Th1(kept[q], 2), (int) Th1(kept[q], 3)};
        int in[4] = {nn[iv[0]], nn[iv[1]], nn[iv[2]], nn[iv[3]]};
        t[q].set(v, in, Th1[kept[q]].lab);
        for (int f = 0; f < 4; ++f)
        {
            Face o = {iv[Tet::nvadj[f][0]], iv[Tet::nvadj[f][1]], iv[Tet::nvadj[f][2]]}, sf = o;
            std::sort(sf.begin(), sf.end());
            faces[sf]++; oriented[sf] = o;
        }
    }
    int nbe = 0;
    for (map< Face, int >::const_iterator e = faces.begin(); e != faces.end(); ++e) if (e->second == 1) nbe++;
    Triangle3 *b = new Triangle3[nbe];
    nbe = 0;
    for (map< Face, int >::const_iterator e = faces.begin(); e != faces.end(); ++e)
        if (e->second == 1)
        {
            map< Face, long >::const_iterator l = blab.find(e->first);
            const long lab = l != blab.end() ? l->second : -111111;// the border of Th1, or a new border
            const Face &o = oriented[e->first];
            int pp[3] = {nn[o[0]], nn[o[1]], nn[o[2]]};
            b[nbe++].set(v, pp, lab);
        }
    Mesh3 *p = new Mesh3(nv, nt, nbe, v, t, b);
    p->BuildGTree();
    return p;
}

// the operators barycentermesh(Th [, owned=D[]]) (mesh) and barycentermesh(Th [, method] [, owned=D[]]) (mesh3)
template<class MMesh>
class BarycenterMesh_Op : public E_F0mps
{
public:
    typedef const MMesh *pmm;
    Expression eTh, emethod;
    static const int n_name_param = 2;
    static basicAC_F0::name_and_type name_param[];
    Expression nargs[n_name_param];
    BarycenterMesh_Op(const basicAC_F0 &args, Expression th, Expression m) : eTh(th), emethod(m) { args.SetNameParam(n_name_param, name_param, nargs); }
    AnyType operator()(Stack stack) const;
};
template<class MMesh>
basicAC_F0::name_and_type BarycenterMesh_Op<MMesh>::name_param[] = { {"owned", &typeid(KN<double> *)}, {"addborder", &typeid(bool)} };
const MeshL *BarycenterMeshL(const MeshL *const &pTh);
static const MeshL *BarycenterMeshLBorder(const MeshL *const &pTh);
static const Mesh *BarycenterMeshMethod(const Mesh *const &pTh, long, bool border) { return border ? BarycenterMeshBorder(pTh) : BarycenterMesh(pTh); }
static const MeshL *BarycenterMeshMethod(const MeshL *const &pTh, long, bool border) { return border ? BarycenterMeshLBorder(pTh) : BarycenterMeshL(pTh); }
static const Mesh3 *BarycenterMeshMethod(const Mesh3 *const &pTh, long method, bool border)
{
    return BarycenterMesh3(pTh, method, border);
}
template<class MMesh>
AnyType BarycenterMesh_Op<MMesh>::operator()(Stack stack) const
{
    pmm pTh = GetAny<pmm>((*eTh)(stack));
    const long method = emethod ? GetAny<long>((*emethod)(stack)) : 0L;
    KN<double> *owned = nargs[0] ? GetAny<KN<double> *>((*nargs[0])(stack)) : 0;
    const bool border = nargs[1] ? GetAny<bool>((*nargs[1])(stack)) : true;// the default: with the border of Th
    pmm pTh1 = BarycenterMeshMethod(pTh, method, border);
    if (owned)
    {
        pmm pPart = OwnedPart(pTh1, *owned, pTh);
        ((MMesh *) pTh1)->destroy();
        pTh1 = pPart;
    }
    Add2StackOfPtr2FreeRC(stack, (MMesh *) pTh1);
    return SetAny<pmm>(pTh1);
}
template<class MMesh>
class BarycenterMesh_OneOp : public OneOperator
{
public:
    bool withmethod;
    BarycenterMesh_OneOp() : OneOperator(atype<const MMesh *>(), atype<const MMesh *>()), withmethod(false) {}
    BarycenterMesh_OneOp(int) : OneOperator(atype<const MMesh *>(), atype<const MMesh *>(), atype<long>()), withmethod(true) {}
    E_F0 *code(const basicAC_F0 &args) const
    {
        Expression m = 0;
        if (withmethod) m = t[1]->CastTo(args[1]);
        return new BarycenterMesh_Op<MMesh>(args, t[0]->CastTo(args[0]), m);
    }
};

// ---------------------------------------------------------------------------------------------------------------------

// barycentermesh(ThL): the 1D version (meshL), the meshL Th1 whose vertices are the middles of the segments of Th (the
// vertex i of Th1: the middle of the segment i of Th): the values of a P0 function of Th are the values of a P1
// function of Th1, in the same order. A vertex of Th between 2 segments: one segment of Th1 between their middles, in
// the direction of the segments of Th (a branching vertex, more than 2 segments: the middles joined one after the
// other); the segments of Th1: label 0. The border of Th1: the middle of the segment of each border point of Th, with
// its label (a closed curve: no border). A middle in no segment of Th1 (a mesh of one segment): error
const MeshL *BarycenterMeshL(const MeshL *const &pTh)
{
    ffassert(pTh);
    const MeshL &Th = *pTh;
    const int nt = Th.nt, nv = Th.nv;
    vector< vector<int> > seg(nv);// the segments of each vertex
    for (int k = 0; k < nt; ++k) for (int j = 0; j < 2; ++j) seg[Th(k, j)].push_back(k);
    vector< pair<int,int> > edges;
    KN<int> used(nt); used = 0;
    for (int a = 0; a < nv; ++a)
        for (size_t q = 0; q + 1 < seg[a].size(); ++q)
        {
            int k0 = seg[a][q], k1 = seg[a][q+1];
            if (Th(k0, 1) != a && Th(k1, 1) == a) swap(k0, k1);// from the segment ending at a to the segment starting at a
            edges.push_back(make_pair(k0, k1));
            used[k0]++; used[k1]++;
        }
    for (int k = 0; k < nt; ++k)
        if (used[k] == 0) ExecError("barycentermesh (meshL): the middle of a segment in no segment of Th1 (a segment alone)");
    MeshL::Vertex *v = new MeshL::Vertex[nt];
    for (int k = 0; k < nt; ++k)
    {
        R3 G = (R3(Th[k][0]) + R3(Th[k][1]))/2.;
        v[k].x = G.x; v[k].y = G.y; v[k].z = G.z; v[k].lab = 0;
    }
    MeshL::Element *t = new MeshL::Element[edges.size()];
    for (size_t i = 0; i < edges.size(); ++i) { int e[2] = {edges[i].first, edges[i].second}; t[i].set(v, e, 0); }
    // the border: the middle of the segment of each border point of Th
    vector< pair<int,long> > bp;
    for (int i = 0; i < Th.nbe; ++i)
    {
        const int a = Th(Th.be(i)[0]);
        for (size_t q = 0; q < seg[a].size(); ++q) bp.push_back(make_pair(seg[a][q], (long) Th.be(i).lab));
    }
    MeshL::BorderElement *b = new MeshL::BorderElement[bp.size()];
    for (size_t i = 0; i < bp.size(); ++i) { int p[1] = {bp[i].first}; b[i].set(v, p, bp[i].second); }
    MeshL *pTh1 = new MeshL(nt, (int) edges.size(), (int) bp.size(), v, t, b);
    pTh1->BuildGTree();
    return pTh1;
}

// barycentermesh(ThL, addborder=1): the same with the border points of Th: the vertices are the middles of the segments of
//   Th (0..nt-1), then the border points of Th (nt, ...), each one joined to the middle of its segment; the border of
//   Th1: the border points of Th, with their labels
static const MeshL *BarycenterMeshLBorder(const MeshL *const &pTh)
{
    ffassert(pTh);
    const MeshL &Th = *pTh;
    const int nt = Th.nt, nv = Th.nv, nb = Th.nbe;
    vector< vector<int> > seg(nv);// the segments of each vertex
    for (int k = 0; k < nt; ++k) for (int j = 0; j < 2; ++j) seg[Th(k, j)].push_back(k);
    vector< pair<int,int> > edges;
    for (int a = 0; a < nv; ++a)
        for (size_t q = 0; q + 1 < seg[a].size(); ++q)
        {
            int k0 = seg[a][q], k1 = seg[a][q+1];
            if (Th(k0, 1) != a && Th(k1, 1) == a) swap(k0, k1);
            edges.push_back(make_pair(k0, k1));
        }
    MeshL::Vertex *v = new MeshL::Vertex[nt + nb];
    for (int k = 0; k < nt; ++k)
    {
        R3 G = (R3(Th[k][0]) + R3(Th[k][1]))/2.;
        v[k].x = G.x; v[k].y = G.y; v[k].z = G.z; v[k].lab = 0;
    }
    for (int i = 0; i < nb; ++i)
    {
        const int a = Th(Th.be(i)[0]);
        v[nt+i].x = Th(a).x; v[nt+i].y = Th(a).y; v[nt+i].z = Th(a).z; v[nt+i].lab = Th.be(i).lab;
        for (size_t q = 0; q < seg[a].size(); ++q)
        {
            const int k = seg[a][q];
            if (Th(k, 0) == a) edges.push_back(make_pair(nt + i, k)); else edges.push_back(make_pair(k, nt + i));// the direction of Th
        }
    }
    MeshL::Element *t = new MeshL::Element[edges.size()];
    for (size_t i = 0; i < edges.size(); ++i) { int e[2] = {edges[i].first, edges[i].second}; t[i].set(v, e, 0); }
    MeshL::BorderElement *b = new MeshL::BorderElement[nb];
    for (int i = 0; i < nb; ++i) { int p[1] = {nt + i}; b[i].set(v, p, Th.be(i).lab); }
    MeshL *pTh1 = new MeshL(nt + nb, (int) edges.size(), nb, v, t, b);
    pTh1->BuildGTree();
    return pTh1;
}

// barycentermesh(ThS): the surface version (meshS), the meshS Th1 whose vertices are the barycenters of the triangles
// of Th (the vertex i of Th1: the barycenter of the triangle i of Th): the values of a P0 function of Th are the
// values of a P1 function of Th1, in the same order. On the surface, no Delaunay triangulation: the dual cell of each
// vertex a of Th, the polygon of the barycenters of the triangles around a (closed by the segment between the first
// and the last one for a vertex of the border), cut in triangles (CutPolygon, seen along the normal at a), with the
// orientation of Th; the triangles of Th1: label 0. The border of Th1 (the edges of one triangle): the label of the
// nearest border edge of Th. A barycenter in no triangle of Th1: error
const MeshS *BarycenterMeshS(const MeshS *const &pTh)
{
    ffassert(pTh);
    const MeshS &Th = *pTh;
    const int nt = Th.nt, nv = Th.nv;
    typedef std::array<int, 3> Tri;
    vector<R3> G(nt);// the barycenters
    for (int k = 0; k < nt; ++k) G[k] = (R3(Th[k][0]) + R3(Th[k][1]) + R3(Th[k][2]))/3.;
    vector<int> first(nv, -1);// a triangle of each vertex
    vector<R3> nrm(nv, R3(0., 0., 0.));// the normal at each vertex
    for (int k = 0; k < nt; ++k)
    {
        R3 N = R3(Th[k][0], Th[k][1])^R3(Th[k][0], Th[k][2]);
        for (int j = 0; j < 3; ++j) { first[Th(k, j)] = k; nrm[Th(k, j)] += N; }
    }
    vector<Tri> tris;
    KN<int> used(nt); used = 0;
    for (int a = 0; a < nv; ++a)
    {
        if (first[a] < 0) continue;
        // the 2 triangles adjacent to cur by its 2 edges containing a (-1: the border)
        auto nbrs = [&](int cur, int *n) {
            int q = 0;
            for (int l = 0; l < 3; ++l)
                if (Th(cur, l) != a) { int e = l, kk = Th.ElementAdj(cur, e); n[q++] = (kk >= 0 && kk != cur) ? kk : -1; }
        };
        const int k = first[a];
        int n[2], start = k;
        bool open = false;
        nbrs(k, n);
        if (n[0] < 0) open = true;
        else
        {// back to the border (open ring) or to k (closed ring)
            int p = k, c = n[0];
            for (int it = 0; it < nt && c != k; ++it)
            {
                int m[2]; nbrs(c, m);
                int nx = (m[0] == p) ? m[1] : m[0];
                if (nx < 0) { start = c; open = true; break; }
                p = c; c = nx;
            }
        }
        vector<int> ring(1, start);
        for (int prev = -1, cur = start; (int) ring.size() <= nt;)
        {
            int m[2]; nbrs(cur, m);
            int nx = (prev < 0) ? ((open && m[0] < 0) ? m[1] : m[0]) : ((m[0] == prev) ? m[1] : m[0]);
            if (nx < 0 || nx == start) break;
            ring.push_back(nx); prev = cur; cur = nx;
        }
        if (ring.size() < 3) continue;
        if (open)
        {// a vertex of the border: the polygon is closed by the segment (last, first); a on the side of the polygon (a
         // corner of Th going inside, more than a half turn of triangles around a): this segment is out of Th, no polygon
            const int m = ring.size();
            double tot = 0;
            for (int i = 1; i + 1 < m; ++i) tot += (((G[ring[i]] - G[ring[0]])^(G[ring[i+1]] - G[ring[0]])), nrm[a]);
            const double c = (((G[ring[0]] - G[ring[m-1]])^(R3(Th(a)) - G[ring[m-1]])), nrm[a]);
            if (c*tot > 1e-12*tot*tot) continue;
        }
        vector<Tri> PT;
        CutPolygon(G, ring, nrm[a], PT);
        for (size_t i = 0; i < PT.size(); ++i)
        {
            Tri T = PT[i];
            if ((((G[T[1]] - G[T[0]])^(G[T[2]] - G[T[0]])), nrm[a]) < 0) swap(T[1], T[2]);// the orientation of Th
            tris.push_back(T);
            for (int j = 0; j < 3; ++j) used[T[j]]++;
        }
    }
    for (int k = 0; k < nt; ++k)
        if (used[k] == 0)
        {
            cerr << "  barycentermesh (meshS): the barycenter (" << G[k].x << ", " << G[k].y << ", " << G[k].z << ") of the triangle "
                 << k << " of Th is in no triangle of Th1" << endl;
            ExecError("barycentermesh (meshS): a barycenter in no triangle of Th1");
        }
    // the border: the edges of one triangle, the label of the nearest border edge of Th (among the ones of the vertices
    // of the 2 triangles of Th, all of them if none)
    vector< vector<int> > bf(nv);// the border edges of each vertex
    for (int i = 0; i < Th.nbe; ++i) for (int j = 0; j < 2; ++j) bf[Th(Th.be(i)[j])].push_back(i);
    map< pair<int,int>, pair<int, pair<int,int> > > edges;
    for (size_t i = 0; i < tris.size(); ++i)
        for (int j = 0; j < 3; ++j)
        {
            int p = tris[i][j], q = tris[i][(j+1)%3];
            pair<int, pair<int,int> > &E = edges[make_pair(min(p,q), max(p,q))];
            E.first++; E.second = make_pair(p, q);
        }
    int nbe1 = 0;
    for (map< pair<int,int>, pair<int, pair<int,int> > >::const_iterator E = edges.begin(); E != edges.end(); ++E) if (E->second.first == 1) nbe1++;
    MeshS::Vertex *v = new MeshS::Vertex[nt];
    for (int k = 0; k < nt; ++k) { v[k].x = G[k].x; v[k].y = G[k].y; v[k].z = G[k].z; v[k].lab = 0; }
    MeshS::Element *t = new MeshS::Element[tris.size()];
    for (size_t i = 0; i < tris.size(); ++i) { int iv[3] = {tris[i][0], tris[i][1], tris[i][2]}; t[i].set(v, iv, 0); }
    MeshS::BorderElement *b = new MeshS::BorderElement[nbe1];
    nbe1 = 0;
    for (map< pair<int,int>, pair<int, pair<int,int> > >::const_iterator E = edges.begin(); E != edges.end(); ++E)
    {
        if (E->second.first != 1) continue;
        const int k2[2] = {E->first.first, E->first.second};
        const R3 M = (G[k2[0]] + G[k2[1]])/2.;
        double dmin = 1e300; long lab = 0;
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 3; ++j)
            {
                const vector<int> &F = bf[Th(k2[i], j)];
                for (size_t q = 0; q < F.size(); ++q)
                {
                    const MeshS::BorderElement &B = Th.be(F[q]);
                    R3 D = (R3(B[0]) + R3(B[1]))/2. - M;
                    double d = (D, D);
                    if (d < dmin) { dmin = d; lab = B.lab; }
                }
            }
        if (dmin == 1e300)
            for (int i = 0; i < Th.nbe; ++i)
            {
                const MeshS::BorderElement &B = Th.be(i);
                R3 D = (R3(B[0]) + R3(B[1]))/2. - M;
                double d = (D, D);
                if (d < dmin) { dmin = d; lab = B.lab; }
            }
        int iv[2] = {E->second.second.first, E->second.second.second};
        b[nbe1++].set(v, iv, lab);
    }
    // 10.: no border edge added by the angle between 2 triangles (a closed surface: no border)
    MeshS *pTh1 = new MeshS(nt, (int) tris.size(), nbe1, v, t, b, false, false, false, 1, 1e-6, false, 10.);
    pTh1->BuildGTree();
    return pTh1;
}

double sumwtabprod(const KN<double> &aa,const KN<long> &bb,const KN<double> &ww,const long &normalize,KN<double> &cc) {
 //aa: input array
 //bb: local number of relevant values in array
 //ww: weights
 // normalize=1 indicates that we have to normalize so that for each local array the sum of weights is 1
 //cc: result
 long nvp = aa.N();
 long nv = bb.N();
 long np = nvp/nv;
 ffassert((aa.N()==nv*np)&&(cc.N()==nv)&&(ww.N()==nv*np));
 KN<double> sumw(nv);
 if (normalize==1) {
  for (long i=0;i<nv;++i) {
   double sumwloc=0.;
   for (long j=0;j<bb(i);++j) {
    sumwloc+=ww(i*np+j);
   }
   sumw(i)=sumwloc;
  }
 }
 else sumw=1.;
 for (long i=0;i<nv;++i) {
  double sumloc=0.;
  for (long j=0;j<bb(i);++j) {
   sumloc+=aa(i*np+j)*ww(i*np+j);
  }
  cc(i)=sumloc/sumw(i);
 }
 return 0.;
}// end of sumwtabprod

double limiterfunc(double amin,double amax,const long &ilimitertype){
    //ilimitertype = 2: minmod, 3:Sweby, 4: Van Albada 1
    static const double betasweby=1.5;
    double result;
    double asum=amin+amax,absdiff=abs(amax-amin);
    amin=.5*(asum-absdiff);amax=.5*(asum+absdiff);
    if (ilimitertype==2) {
      result=max(amin,0.)+min(amax,0.);//minmod limiter
    } else if (ilimitertype==3) {
      double a1=min(abs(amin),betasweby*amax*amin/(abs(amin)+1.e-30));
      double a2=min(betasweby*abs(amin),amax*amin/(abs(amin)+1.e-30));
      result=amin/(abs(amin)+1.e-30)*max(0.,max(a1,a2));//Sweby limiter
    } else if (ilimitertype==4) {
      result=max(0.,amin*amax)*(amin+amax)/(amin*amin+amax*amax+1.e-30);// Van Albada 1 limiter
    } else {cout << "unknown limiter type" << endl;ffassert(0);}
    return result;
}

// gas dynamics numerical flux (HLLC/Suliciu)
double numfluxgd(const double &gamma,const double* statele,const double* stateri,const double* normalp,double &absvp,double* Fluxesvect)
{
  // statele, stateri: left state, right state
  // normalp: normal
  // absvp: max propagation speed
  // Fluxesvect: numerical flux
  double rhol=statele[0],rhor=stateri[0],uxl=statele[1],uxr=stateri[1],uyl=statele[2],uyr=stateri[2],el=statele[3],er=stateri[3],norx=normalp[0],nory=normalp[1];
  double uxlprime=(norx)*uxl+(nory)*uyl;//rotation in normal/tangent directions
  double uylprime=-(nory)*uxl+(norx)*uyl;
  double uxrprime=(norx)*uxr+(nory)*uyr;
  double uyrprime=-(nory)*uxr+(norx)*uyr;
  double numrhouxprime,numrhouyprime;// num flux in normal/tangent directions

  if ((rhol<=0.)&&(rhor<=0.)) {//test vacuum
   absvp=max(abs(uxlprime),abs(uxrprime));
   Fluxesvect[0]=0.;
   numrhouxprime=0.;
   numrhouyprime=0.;
   Fluxesvect[3]=0.;
   //Fluxesvect[4]=0.;//entropy flux
  }
  else {
   double povrhol=(gamma-1.)*el;
   double povrhor=(gamma-1.)*er;
   double pl=povrhol*rhol;
   double pr=povrhor*rhor;
   double sl=max(1.e-30,sqrt(gamma*povrhol));
   double sr=max(1.e-30,sqrt(gamma*povrhor));
   double al,ar;
   if (pr-pl>=0.) {
    al=sl+.5*(gamma+1.)*max(0.,(pr-pl)/max(1.e-30,rhor)/sr+uxlprime-uxrprime);
    if (rhol>0.) {ar=sr+.5*(gamma+1.)*max(0.,(pl-pr)/max(1.e-30,rhol)/al+uxlprime-uxrprime);}
    else {ar=sr;}
    }
   else {
    ar=sr+.5*(gamma+1.)*max(0.,(pl-pr)/max(1.e-30,rhol)/sl+uxlprime-uxrprime);
    if (rhor>0.) {al=sl+.5*(gamma+1.)*max(0.,(pr-pl)/max(1.e-30,rhor)/ar+uxlprime-uxrprime);}
    else {al=sl;}
   }
   double cl=al*rhol;
   double cr=ar*rhor;
   double povcl,povcr;
   if (al>0.) {povcl=povrhol/al;}
   else {povcl=0.;}
   if (ar>0.) {povcr=povrhor/ar;}
   else {povcr=0.;}
   // eigenvalues
   double vp1=uxlprime-al;
   double us=(cl*uxlprime+cr*uxrprime-(pr-pl))/(cl+cr);
   double vp3=uxrprime+ar;
   absvp=max(abs(vp1),abs(vp3));
   // according to the intermediate state status
   if (vp1>=0.) {
    Fluxesvect[0]=rhol*uxlprime;
    numrhouxprime=rhol*uxlprime*uxlprime+pl;
    numrhouyprime=rhol*uylprime*uxlprime;
    Fluxesvect[3]=(rhol*(uxlprime*uxlprime/2.+uylprime*uylprime/2.+el)+pl)*uxlprime;
    //Fluxesvect[4]=-rhol*log(pow(max(1.e-30,povrhol),(1./gamma))/pow(max(1.e-30,rhol),(1.-1./gamma)))*uxlprime;//entropy flux
   }
   else if (us>=0.) {
    double rhos=cl/(al+(cr*(uxrprime-uxlprime)-(pr-pl))/(cl+cr));
    double pisovcl=(cr*povcl+pr-cr*(uxrprime-uxlprime))/(cl+cr);
    double es=el-.5*povcl*povcl+.5*pisovcl*pisovcl;
    Fluxesvect[0]=rhos*us;
    numrhouxprime=rhos*us*us+pisovcl*cl;
    numrhouyprime=rhos*uylprime*us;
    Fluxesvect[3]=(rhos*(us*us/2.+uylprime*uylprime/2.+es)+pisovcl*cl)*us;
    //Fluxesvect[4]=-rhos*log(pow(max(1.e-30,povrhol),(1./gamma))/pow(max(1.e-30,rhol),(1.-1./gamma)))*us;//entropy flux
    }
   else if (vp3>=0.){
    double rhos=cr/(ar+(cl*(uxrprime-uxlprime)+(pr-pl))/(cl+cr));
    double pisovcr=(pl+cl*povcr-cl*(uxrprime-uxlprime))/(cl+cr);
    double es=er-.5*povcr*povcr+.5*pisovcr*pisovcr;
    Fluxesvect[0]=rhos*us;
    numrhouxprime=rhos*us*us+pisovcr*cr;
    numrhouyprime=rhos*uyrprime*us;
    Fluxesvect[3]=(rhos*(us*us/2.+uyrprime*uyrprime/2.+es)+pisovcr*cr)*us;
    //Fluxesvect[4]=-rhos*log(pow(max(1.e-30,povrhor),(1./gamma))/pow(max(1.e-30,rhor),(1.-1./gamma)))*us;//entropy flux
   }
   else {
    Fluxesvect[0]=rhor*uxrprime;
    numrhouxprime=rhor*uxrprime*uxrprime+pr;
    numrhouyprime=rhor*uyrprime*uxrprime;
    Fluxesvect[3]=(rhor*(uxrprime*uxrprime/2.+uyrprime*uyrprime/2.+er)+pr)*uxrprime;
    //Fluxesvect[4]=-rhor*log(pow(max(1.e-30,povrhor),(1./gamma))/pow(max(1.e-30,rhor),(1.-1./gamma)))*uxrprime;//entropy flux
   }
  }//end of test vacuum
  // recover num flux in x,y directions
  Fluxesvect[1]=(norx)*numrhouxprime-(nory)*numrhouyprime;
  Fluxesvect[2]=(nory)*numrhouxprime+(norx)*numrhouyprime;
  return 0.0;    // dummy return value.
}//end of numfluxgd
// ============================================================================
// ===== FE functions of FreeFEM in 1D (meshL), 2D (mesh), 3D (mesh3)  ========
// ============================================================================
// the fespace of a FE function (FEbase<double,v_fes>, FEbase<double,v_fes3>, FEbase<double,v_fesL>)
template< class FEB > static typename FEB::FESpace &FreeVol_Vh(FEB *b) { return *b; }
// the same code for the FEbase of the dimension of the function
#define FREEVOL_FE_CASE(EXPR) \
    switch (dim) { \
        case 2: { pferbase b = f2.first; EXPR; } \
        case 3: { pf3rbase b = f3.first; EXPR; } \
        case 1: { pfLrbase b = fL.first; EXPR; } \
        case 4: { pfSrbase b = fS.first; EXPR; } \
    }

KN<double> *FreeVol_FE::x() const { FREEVOL_FE_CASE(return b ? b->x() : 0) return 0; }
int FreeVol_FE::comp() const { return dim == 2 ? f2.second : (dim == 3 ? f3.second : (dim == 4 ? fS.second : fL.second)); }
int FreeVol_FE::N() const { FREEVOL_FE_CASE(return FreeVol_Vh(b).N) return 0; }
long FreeVol_FE::NbOfDF() const { FREEVOL_FE_CASE(return FreeVol_Vh(b).NbOfDF) return 0; }
long FreeVol_FE::NbOfNodes() const { FREEVOL_FE_CASE(return FreeVol_Vh(b).NbOfNodes) return 0; }
int FreeVol_FE::MaxNbDFPerElement() const { FREEVOL_FE_CASE(return FreeVol_Vh(b).MaxNbDFPerElement) return 0; }
long FreeVol_FE::dof(long k, int i) const { FREEVOL_FE_CASE(return FreeVol_Vh(b)(k, i)) return 0; }
const void *FreeVol_FE::mesh() const { FREEVOL_FE_CASE(return &FreeVol_Vh(b).Th) return 0; }
const RefCounter *FreeVol_FE::meshrc() const { FREEVOL_FE_CASE(return &FreeVol_Vh(b).Th) return 0; }
KN_<double> FreeVol_FE::values() const {
    KN<double> &pv = *x();
    long nn = NbOfDF() / N();    // number of dof by component
    return pv(SubArray(nn, comp(), N()));
}
#undef FREEVOL_FE_CASE

// ============================================================================
// ========== geometry of the mesh (the same in 1D, 2D, 3D)   =================
// ============================================================================
static void FreeVol_GeomAlloc(FreeVol_Geom &g)
{
    long nkf = g.nt * g.nf;
    g.meas.resize(g.nt); g.G.resize(g.nt);
    g.adj.resize(nkf); g.adjf.resize(nkf); g.fmeas.resize(nkf); g.N.resize(nkf); g.F.resize(nkf);
    g.flab.resize(nkf); g.fvert.resize(nkf * g.nvf);
    g.flab = 0L;
    g.nper = 0; g.pshift.resize(0); g.vper.resize(0); g.plab.resize(0);    // no periodic (SetPeriodic)
}

static void FreeVol_GeomCount(FreeVol_Geom &g)
{
    g.nbdry = 0;
    for (long kf = 0; kf < g.nt * g.nf; ++kf) if (g.adj[kf] < 0) g.nbdry++;
    g.nfaces = (g.nt * g.nf - g.nbdry) / 2 + g.nbdry;
}

// 2D: the mesh of FreeFEM (the computations as before the generic version: same results)
void FreeVol_Geom::build(const Mesh &Th)
{
    static const R2 GH(1./3.,1/3.),PE[3]={R2(0.5,0.5),R2(0.,0.5),R2(0.5,0.)};
    dim = 2; tdim = 2; fedim = 2; surf = false; nf = 3; nvf = 2; nt = Th.nt; nv = Th.nv; pTh = &Th;
    FreeVol_GeomAlloc(*this);
    for (long k = 0; k < nt; ++k) {
        const Triangle &K = Th[k];
        R2 Gk = K(GH);
        G[k] = R3(Gk.x, Gk.y, 0.);
        meas[k] = K.area;
        for (int e = 0; e < 3; ++e) {
            long kf = 3 * k + e;
            int ee = e;
            long ko = Th.ElementAdj(k, ee);
            adj[kf] = (ko == k || ko < 0) ? -1 : ko;
            adjf[kf] = adj[kf] < 0 ? -1 : ee;
            R2 E = K.Edge(e);
            double le = K.lenEdge(e);
            R2 Nn = E.perp() / -le;
            N[kf] = R3(Nn.x, Nn.y, 0.);
            fmeas[kf] = le;
            R2 Fe = K(PE[e]);
            F[kf] = R3(Fe.x, Fe.y, 0.);
            fvert[kf * 2] = Th(k, (e + 1) % 3);
            fvert[kf * 2 + 1] = Th(k, (e + 2) % 3);
        }
    }
    for (long ib = 0; ib < Th.neb; ++ib) {    // the labels of the true boundary (not the internal borders)
        int ie;
        long k = Th.BoundaryElement(ib, ie);
        if (adj[3 * k + ie] < 0) flab[3 * k + ie] = Th.be(ib).lab;
    }
    FreeVol_GeomCount(*this);
}

// 1D (meshL) and 3D (mesh3): the generic meshes of FreeFEM
template< class MeshT >
static void FreeVol_GeomBuildG(FreeVol_Geom &g, const MeshT &Th, int dim)
{
    typedef typename MeshT::Element E;
    g.dim = dim; g.tdim = dim; g.fedim = dim; g.surf = false;
    g.nf = E::nea; g.nvf = E::nva; g.nt = Th.nt; g.nv = Th.nv; g.pTh = &Th;
    FreeVol_GeomAlloc(g);
    for (long k = 0; k < g.nt; ++k) {
        const E &K = Th[k];
        R3 Gk(0., 0., 0.);
        for (int i = 0; i < E::nv; ++i) Gk += (R3)K[i];
        g.G[k] = Gk / E::nv;
        g.meas[k] = K.mesure();
        for (int e = 0; e < g.nf; ++e) {
            long kf = k * g.nf + e;
            int j = e;
            long ko = Th.ElementAdj(k, j);    // < 0 on the boundary
            g.adj[kf] = ko >= 0 ? ko : -1;
            g.adjf[kf] = ko >= 0 ? j : -1;
            R3 Nn = K.N(e);                    // outward, |N| = 2 area (3D), length (1D)
            double ln = Nn.norme();
            g.N[kf] = Nn / ln;
            g.fmeas[kf] = dim == 3 ? 0.5 * ln : 1.;
            R3 Fe(0., 0., 0.);
            for (int l = 0; l < g.nvf; ++l) {
                int iv = E::nvadj[e][l];
                g.fvert[kf * g.nvf + l] = Th(k, iv);
                Fe += (R3)K[iv];
            }
            g.F[kf] = Fe / g.nvf;
        }
    }
    for (long ib = 0; ib < Th.nbe; ++ib) {
        int ie;
        long k = Th.BoundaryElement(ib, ie);
        if (g.adj[k * g.nf + ie] < 0) g.flab[k * g.nf + ie] = Th.be(ib).lab;
    }
    FreeVol_GeomCount(g);
}
void FreeVol_Geom::build(const Mesh3 &Th) { FreeVol_GeomBuildG(*this, Th, 3); }
void FreeVol_Geom::build(const MeshL &Th) { FreeVol_GeomBuildG(*this, Th, 1); }
// surface (meshS): the triangles in 3D, the faces are the edges, N = the unit outward conormal (in the plane of
// the triangle, orthogonal to the edge), Nc = the unit normal of the triangle
void FreeVol_Geom::build(const MeshS &Th)
{
    typedef MeshS::Element E;
    dim = 3; tdim = 2; fedim = 4; surf = true; nf = 3; nvf = 2; nt = Th.nt; nv = Th.nv; pTh = &Th;
    FreeVol_GeomAlloc(*this);
    Nc.resize(nt);
    for (long k = 0; k < nt; ++k) {
        const E &K = Th[k];
        R3 P[3] = {K[0], K[1], K[2]};
        G[k] = (P[0] + P[1] + P[2]) / 3.;
        R3 nk = (P[1] - P[0]) ^ (P[2] - P[0]);
        double ln = nk.norme();
        meas[k] = 0.5 * ln;
        Nc[k] = nk / ln;
        for (int e = 0; e < 3; ++e) {
            long kf = 3 * k + e;
            int j = e;
            long ko = Th.ElementAdj(k, j);    // < 0 on the boundary
            adj[kf] = ko >= 0 ? ko : -1;
            adjf[kf] = ko >= 0 ? j : -1;
            int ia = E::nvadj[e][0], ib = E::nvadj[e][1];
            R3 A = P[ia], B = P[ib], T = B - A;
            R3 Nn = T ^ Nc[k];               // in the plane of the triangle, orthogonal to the edge
            if ((Nn, P[e] - A) > 0) Nn = -Nn;  // outward: away from the opposite vertex
            N[kf] = Nn / Nn.norme();
            fmeas[kf] = T.norme();
            F[kf] = (A + B) * 0.5;
            fvert[kf * 2] = Th(k, ia);
            fvert[kf * 2 + 1] = Th(k, ib);
        }
    }
    for (long ib = 0; ib < Th.nbe; ++ib) {
        int ie;
        long k = Th.BoundaryElement(ib, ie);
        if (adj[3 * k + ie] < 0) flab[3 * k + ie] = Th.be(ib).lab;
    }
    FreeVol_GeomCount(*this);
}
void FreeVol_Geom::build(const FreeVol_FE &fe)
{
    if (fe.dim == 2) build(*(const Mesh *)fe.mesh());
    else if (fe.dim == 3) build(*(const Mesh3 *)fe.mesh());
    else if (fe.dim == 1) build(*(const MeshL *)fe.mesh());
    else if (fe.dim == 4) build(*(const MeshS *)fe.mesh());
    else ExecError("FreeVol: FE function on a mesh, a mesh3, a meshL or a meshS expected");
}

// 1D and 3D: the gradient in each cell by least squares on the centroids of the neighbours by face
// (exact for an affine function when the cell has dim independent neighbours, 0 otherwise)
// surface: the least squares in the plane of the triangle (basis e1, e2), the gradient tangent (3 components)
// the translation of the neighbour by the face kf (periodic: glued face, 0 otherwise): the centroid of the
// neighbour seen from the cell is G[adj[kf]] + FreeVol_PShift(g, kf)
static inline R3 FreeVol_PShift(const FreeVol_Geom &g, long kf) { return g.pshift.N() ? g.pshift[kf] : R3(); }

static MatriceMorse<R> *FreeVol_MatgradsLSQ(const FreeVol_Geom &g)
{
    int d = g.dim;
    MatriceMorse<R> &A = *new MatriceMorse<R>(d * g.nt, g.nt, 0, 0);
    if (g.surf) {
        for (long k = 0; k < g.nt; ++k) {
            R3 e1 = g.F[3 * k] - g.G[k];
            e1 -= g.Nc[k] * (e1, g.Nc[k]);
            e1 /= e1.norme();
            R3 e2 = g.Nc[k] ^ e1;
            double M[2][2] = {{0, 0}, {0, 0}};
            int nb = 0;
            for (int e = 0; e < 3; ++e) {
                long j = g.adj[3 * k + e];
                if (j < 0) continue;
                R3 D = g.G[j] - g.G[k] + FreeVol_PShift(g, 3 * k + e);
                double w2 = 1. / (D, D), d1 = (D, e1), d2 = (D, e2);
                M[0][0] += w2 * d1 * d1; M[0][1] += w2 * d1 * d2; M[1][1] += w2 * d2 * d2;
                nb++;
            }
            M[1][0] = M[0][1];
            double det = M[0][0] * M[1][1] - M[0][1] * M[1][0];
            if (nb < 2 || !(fabs(det) > 1e-10)) continue;    // not enough neighbours: order 1 in this cell
            double I[2][2] = {{M[1][1] / det, -M[0][1] / det}, {-M[1][0] / det, M[0][0] / det}};
            for (int e = 0; e < 3; ++e) {
                long j = g.adj[3 * k + e];
                if (j < 0) continue;
                R3 D = g.G[j] - g.G[k] + FreeVol_PShift(g, 3 * k + e);
                double w2 = 1. / (D, D), d1 = (D, e1), d2 = (D, e2);
                double c1 = w2 * (I[0][0] * d1 + I[0][1] * d2), c2 = w2 * (I[1][0] * d1 + I[1][1] * d2);
                R3 cg = e1 * c1 + e2 * c2;
                for (int a = 0; a < 3; ++a) {
                    A(3 * k + a, j) += cg[a];
                    A(3 * k + a, k) -= cg[a];
                }
            }
        }
        return &A;
    }
    for (long k = 0; k < g.nt; ++k) {
        double M[3][3] = {{0,0,0},{0,0,0},{0,0,0}}, scale = 0.;
        int nb = 0;
        for (int e = 0; e < g.nf; ++e) {
            long j = g.adj[k * g.nf + e];
            if (j < 0) continue;
            R3 D = g.G[j] - g.G[k] + FreeVol_PShift(g, k * g.nf + e);
            double w2 = 1. / (D, D);
            for (int a = 0; a < d; ++a) for (int b = 0; b < d; ++b) M[a][b] += w2 * D[a] * D[b];
            scale = max(scale, sqrt((D, D)));
            nb++;
        }
        if (nb < d) continue;    // not enough neighbours: no slope (order 1 in this cell)
        double I[3][3], det;
        if (d == 1) { det = M[0][0]; I[0][0] = 1. / det; }
        else if (d == 2) {
            det = M[0][0] * M[1][1] - M[0][1] * M[1][0];
            I[0][0] = M[1][1] / det; I[0][1] = -M[0][1] / det; I[1][0] = -M[1][0] / det; I[1][1] = M[0][0] / det;
        } else {
            det = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
                int a1 = (b + 1) % 3, a2 = (b + 2) % 3, b1 = (a + 1) % 3, b2 = (a + 2) % 3;
                I[a][b] = (M[a1][b1] * M[a2][b2] - M[a1][b2] * M[a2][b1]) / det;   // inverse = cofactors^T / det
            }
        }
        if (!(fabs(det) > 1e-10)) continue;    // the M matrix is dimensionless (weights 1/|D|^2)
        for (int e = 0; e < g.nf; ++e) {
            long j = g.adj[k * g.nf + e];
            if (j < 0) continue;
            R3 D = g.G[j] - g.G[k] + FreeVol_PShift(g, k * g.nf + e);
            double w2 = 1. / (D, D);
            for (int a = 0; a < d; ++a) {
                double c = 0.;
                for (int b = 0; b < d; ++b) c += I[a][b] * w2 * D[b];
                A(d * k + a, j) += c;
                A(d * k + a, k) -= c;
            }
        }
    }
    return &A;
}

// ============================================================================
// ======================== CLASS FreeVol_model ================================
// ============================================================================
double FreeVol_model::SlopeLimiterVF(const KN<double> &w, const KN<double> &Gw, KN<double> &alpha, const long &ilimiter) const
{
    // ilimiter = 0: no limiter, 1: maximum principle type, 2: minmod, 3: Sweby, 4: Van Albada type, 12=1+2, 13=1+3, 14=1+4
    const FreeVol_Geom &g = geom;
    int d = g.dim;
    assert( w.N() == g.nt);//w: values in cells
    assert( Gw.N() == g.nt*d);//Gw: gradient in cells
    assert( alpha.N() == g.nt);//alpha: computed limitation
    for(long k=0; k< g.nt;++k)//loop on cells
    {
        double wk=w[k], wmink = wk, wmaxk = wk;
        for(int e=0;e<g.nf;++e)//loop on the faces of cell k
        {
            long ke=g.adj[k*g.nf+e];
            if(ke >= 0) // face is not on the boundary
            {
                wmink = min(wmink,w[ke]);
                wmaxk = max(wmaxk,w[ke]);
            }
        }
        double a = 1;
        if (ilimiter!=0){
          if ((ilimiter==1)||(ilimiter>10)){
              for(int e=0;e<g.nf;++e)
              {
                  double ae=1;
                  R3 GE = g.F[k*g.nf+e]-g.G[k];//vector joining the centroid of the cell to the centroid of face e
                  double incwe = 0.;
                  for(int c=0;c<d;++c) incwe += Gw[d*k+c]*GE[c];
                  double we = wk + incwe;//value of w at the centroid of the face
                  if (we > wk) ae = .9*(wmaxk-wk)/(we-wk);
                  else if(we < wk ) ae = .9*(wk-wmink)/(wk-we);
                  a = min(a,ae);
              }
          }
          if (ilimiter>1){
              long iilimiter=ilimiter%10;
              for(int e=0;e<g.nf;++e)
              {
                  double ae=1;
                  R3 GE = g.F[k*g.nf+e]-g.G[k];
                  double incwe = 0.;//increment w(E)-w(G)
                  for(int c=0;c<d;++c) incwe += Gw[d*k+c]*GE[c];
                  long ke=g.adj[k*g.nf+e];
                  if(ke >= 0){ // face is not on the boundary
                   double incwee = 0.;//increment computed with the neighbouring gradient
                   for(int c=0;c<d;++c) incwee += Gw[d*ke+c]*GE[c];
                   ae=limiterfunc(incwe+0.*(incwe-incwee),incwee-0.*(incwee-incwe),iilimiter)*incwe/(incwe*incwe+1.e-20);
                  }
                  a = min(a,ae);
              }
          }
        }
        alpha[k]=a;
    }//end of loop on cells
    return 0.;
}//end of FreeVol_model::SlopeLimiterVF

// the slope on the boundary: 0 (ibdryslope=0) or tangent to the boundary (ibdryslope=1):
// one boundary face: projection on the face; 3D, 2 boundary faces: on their common edge;
// tdim boundary faces or more (corner): 0 (the only slope tangent to all of them)
void FreeVol_model::BdrySlope(KN<double> &Gw, const long &ibdryslope) const
{
    const FreeVol_Geom &g = geom;
    int d = g.dim;
    assert( Gw.N() == g.nt*d);
    for(long k=0; k< g.nt;++k)
    {
        R3 Nb[4];
        int nb=0;// the normals of the physical boundary faces of k
        for(int e=0;e<g.nf;++e)
        {
            long kf=k*g.nf+e;
            if(g.adj[kf] < 0 && g.flab[kf] != -111111) Nb[nb++]=g.N[kf];
        }
        if(nb==0) continue;
        if(ibdryslope==0 || nb>=g.tdim) {// zero slope
            for(int c=0;c<d;++c) Gw[d*k+c] = 0.;
        } else if(nb==1) {// imposing Gw.N=0 on the boundary face
            double GwN=0.;
            for(int c=0;c<d;++c) GwN += Gw[d*k+c]*Nb[0][c];
            for(int c=0;c<d;++c) Gw[d*k+c] = Gw[d*k+c] - GwN*Nb[0][c];
        } else {// 3D, 2 boundary faces: the slope along their common edge t = N1 x N2
            R3 t = Nb[0]^Nb[1];
            double tt=(t,t), Gwt=0.;
            for(int c=0;c<d;++c) Gwt += Gw[d*k+c]*t[c];
            for(int c=0;c<d;++c) Gw[d*k+c] = tt > 1e-20 ? Gwt*t[c]/tt : 0.;
        }
    }
}//end of FreeVol_model::BdrySlope

double FreeVol_model::absvp(long kf,const R3 &N,const double *U) const
{
    double l[Neqmax];
    lambda(kf,N,U,l);
    double maxabsl=0.;
    for (int j=0;j<Neq;++j) maxabsl=max(maxabsl,abs(l[j]));
    return maxabsl;
}

double FreeVol_model::lambdamin(long kf,const R3 &N,const double *U) const
{
    double l[Neqmax];
    lambda(kf,N,U,l);
    double minl=l[0];
    for (int j=0;j<Neq;++j) minl=min(minl,l[j]);
    return minl;
}

double FreeVol_model::lambdamax(long kf,const R3 &N,const double *U) const
{
    double l[Neqmax];
    lambda(kf,N,U,l);
    double maxl=l[0];
    for (int j=0;j<Neq;++j) maxl=max(maxl,l[j]);
    return maxl;
}

// the reconstructed value of the unknowns at the centroid of the face kf (gU = 0: order 1)
void FreeVol_model::GetU(long kf,const KN_d *U,const KN<double> *gU,double *u) const
{
    const FreeVol_Geom &g = geom;
    int d = g.dim;
    long k=kf/g.nf;
    R3 GE = g.F[kf]-g.G[k];
    for(long j=0; j<Neq;++j){
       double ukj = U[j][k];
       if(ord>1 && gU){
          double inc = 0.;
          for(int c=0;c<d;++c) inc += gU[j][d*k+c]*GE[c];
          ukj += inc;
       }
       u[j] = ukj;
    }
}

void FreeVol_model::GetUBC(long kf,const KN_d *U,double *u) const
{
    long k=kf/geom.nf;
    for(int j=0; j<Neq;++j){
       double ukj = U[j][k];//given Dirichlet value
       u[j] = ukj;
    }
}

// ============================================================================
// generic finite volume scheme (all the models, all the dimensions)
// ============================================================================
// the limited slopes of the Neq unknowns in each cell: gU[j][dim*k+c]
void FreeVol_model::LimitedSlopes(KN_d *U, KN<double> *gU) const
{
    const FreeVol_Geom &g = geom;
    int d = g.dim;
    KN<double> u(g.nt), grad_u(d*g.nt), alpha_u(g.nt);
    MatriceMorse<R> &MATGRAD = *(matgrad);
    for(long j=0; j<Neq; ++j){
        u=U[j];
        grad_u = MATGRAD * U[j];
        BdrySlope(grad_u,1L);
        SlopeLimiterVF(u,grad_u,alpha_u,limiter);
        gU[j].resize(d*g.nt);
        for(long k=0; k< g.nt; ++k)
            for(int c=0;c<d;++c) gU[j][d*k+c] = alpha_u[k] * grad_u[d*k+c];
    }
}

// initialization of parameters
void FreeVol_model::set(long n,long ordd,long numfluxa,const FreeVol_FE &fe, KN<long> labelBCC, const char *equationn, long limiterr, KN<double> parameterss, KN<long> intparameterss)
{
    if (n < 1 || n > Neqmax) ExecError("FreeVol: the number of equations of the model must be between 1 and Neqmax = 100");
    Neq=n;
    geom.build(fe);
    ord=ordd;
    numflux=numfluxa;
    if (!(equation)) equation=new string;
    *equation=string(equationn);
    limiter=limiterr;
    parameters.resize(parameterss.N());
    parameters=parameterss;
    intparameters.resize(intparameterss.N());
    intparameters=intparameterss;
    labelBC.resize(labelBCC.n);
    labelBC=labelBCC;
    matgrad=0;
    if(ord>1) {
        if(geom.fedim==2) matgrad=Matgrads((const Mesh *)geom.pTh,2);// 2D: the gradients of FreeVol (vertices)
        else matgrad=FreeVol_MatgradsLSQ(geom);// 1D, 3D, surface: least squares on the neighbours
    }
    if(verbosity>4)
        cout << "FreeVol_model::set " << *equation << " dim=" << geom.dim << " Neq=" << Neq << " ord=" << ord << " numflux=" << numflux <<" limiter="<< limiter << " nt=" << geom.nt <<endl;
}

// periodic boundary conditions, fvscheme FV(..., periodic=[[l1,f1],[l2,f2], ...]) (the syntax of a fespace):
// the boundary faces of the label l1 and of the label l2 with the same values of the functions at their vertices
// are glued: each one becomes an interior face between its cell and the cell on the other side (adj, adjf,
// flab = 0), so all the models compute the flux once (conservative, also the non conservative fluxes left/right of
// the interior faces), the slopes and the limiter see the neighbours on the other side
// the glued faces must be the translation of each other (pshift: the translation of the neighbour, used by the
// least squares gradients of 1D, 3D); their vertices are in the same periodic class (vper: a corner of a domain
// periodic in x and y is a class of 4 vertices), the gradients at the vertices (2D, order 2) are computed on the
// triangles around all the vertices of the class, translated (Matgrads)
// 1D (meshL): periodic=[[l1],[l2], ...], the faces are the ends (a point of label l1 glued to the point of label l2)
// 2D (mesh): periodic=[[l1,f1],[l2,f2], ...], a vertex identified by the value of f (1 function)
// 3D (mesh3): periodic=[[l1,f1,g1],[l2,f2,g2], ...], a vertex identified by the values of (f, g) (2 functions)
// surface (meshS): periodic=[[l1,f1],[l2,f2], ...] as in 2D (the faces are the edges), the vertices in 3D; the glued
// edges must be the translation of each other (the conormals of the 2 triangles are not opposite on a curved
// surface: the flux uses their mean, as on the interior edges)
// 2D, 3D, surface: 2 faces are glued when a permutation of the vertices of one gives the same values at all the vertices
void FreeVol_model::SetPeriodic(int nbc, Expression *per, Stack s)
{
    FreeVol_Geom &g = geom;
    if (nbc <= 0) return;
    if (g.fedim < 1 || g.fedim > 4)
        ExecError("fvscheme: periodic= only on a meshL (1D), a mesh (2D), a mesh3 (3D) or a meshS (surface)");
    if (!s) ExecError("fvscheme periodic: no stack to compute the functions of periodic=");
    const int d = g.fedim, nvf = g.nvf;
    const int nk = d == 4 ? 1 : d - 1;    // nk: the functions which identify a vertex (surface: 1, as in 2D)
    const int nl = nk + 1;                // the expressions by label: [label, f (,g)]
    MeshPoint *mp = MeshPointStack(s), smp = *mp;
    const long nkf = g.nt * g.nf;
    g.pshift.resize(nkf);
    g.pshift = R3();
    g.plab.resize(2 * nbc);
    KN<long> uf(g.nv);    // union-find of the periodic classes of the vertices
    for (long i = 0; i < g.nv; ++i) uf[i] = i;
    struct UF { static long find(KN<long> &u, long i) { while (u[i] != i) { u[i] = u[u[i]]; i = u[i]; } return i; } };
    // the coordinates of the vertex i
    auto vcoord = [&](long i) -> R3 {
        if (d == 2) { const R2 &P = (*(const Mesh *)g.pTh)(i); return R3(P.x, P.y, 0.); }
        if (d == 4) return (*(const MeshS *)g.pTh)(i);
        if (d == 1) return (*(const MeshL *)g.pTh)(i);
        return (*(const Mesh3 *)g.pTh)(i);
    };
    // glue the face kf1 to the face kf2: the vertex l of kf1 is the vertex p[l] of kf2
    auto glue = [&](long kf1, long kf2, const int *p) {
        const long k1 = kf1 / g.nf, k2 = kf2 / g.nf;
        if (k1 == k2) ExecError("fvscheme periodic: a cell is glued to itself (mesh too coarse)");
        bool trans = fabs(g.fmeas[kf1] - g.fmeas[kf2]) <= 1e-6 * g.fmeas[kf1];
        if (g.surf) {    // surface: the vertices of the 2 edges differ by the same translation
            const R3 T = g.F[kf1] - g.F[kf2];
            for (int l = 0; l < nvf && trans; ++l)
                trans = (vcoord(g.fvert[nvf * kf1 + l]) - vcoord(g.fvert[nvf * kf2 + p[l]]) - T).norme() <= 1e-6 * g.fmeas[kf1];
        }
        else trans = trans && (g.N[kf1] + g.N[kf2]).norme() <= 1e-6;
        if (!trans) ExecError("fvscheme periodic: 2 glued faces must be the translation of each other");
        g.adj[kf1] = k2; g.adjf[kf1] = kf2 % g.nf;
        g.adj[kf2] = k1; g.adjf[kf2] = kf1 % g.nf;
        g.flab[kf1] = g.flab[kf2] = 0;
        g.pshift[kf1] = g.F[kf1] - g.F[kf2];
        g.pshift[kf2] = g.F[kf2] - g.F[kf1];
        g.nper += 2;
        for (int l = 0; l < nvf; ++l) {    // the vertices glued are the same vertex
            long r1 = UF::find(uf, g.fvert[nvf * kf1 + l]), r2 = UF::find(uf, g.fvert[nvf * kf2 + p[l]]);
            if (r1 != r2) uf[r1] = r2;
        }
    };
    // the permutations of the vertices of a face (2 in 2D, 6 in 3D)
    static const int perm2[2][3] = {{0, 1, 2}, {1, 0, 2}};
    static const int perm3[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    const int np = nvf == 3 ? 6 : (nvf == 2 ? 2 : 1);
    const int (*perms)[3] = nvf == 3 ? perm3 : perm2;
    const int ne = 2 * nl;    // the expressions by pair: [label1, f1 (,g1)], [label2, f2 (,g2)]
    // domain decomposition (the local mesh has faces of label -111111, the border of the local mesh): macro_ddm with
    // ThPeriodicity (the labels) puts all the elements near the periodic borders on one process, the other processes
    // have no periodic face; a face whose partner is not in the local mesh becomes a face of the border of the local
    // mesh (-111111: its cell is an overlap cell, set again by the exchange)
    bool ddm = false;
    for (long kf = 0; kf < nkf && !ddm; ++kf) ddm = g.adj[kf] < 0 && g.flab[kf] == -111111;
    long ncut = 0;
    for (int ip = 0; ip < nbc; ++ip) {
        Expression *pp = per + ne * ip;
        long lab[2] = {GetAny< long >((*pp[0])(s)), GetAny< long >((*pp[nl])(s))};
        g.plab[2 * ip] = lab[0]; g.plab[2 * ip + 1] = lab[1];
        vector< long > L[2];       // the boundary faces of the 2 labels
        vector< double > key[2];   // the values of the nk functions at the nvf vertices of each face
        double hmn = 1e300;
        for (int side = 0; side < 2; ++side)
            for (long kf = 0; kf < nkf; ++kf)
                if (g.adj[kf] < 0 && g.flab[kf] == lab[side]) {
                    L[side].push_back(kf);
                    if (!nk) continue;
                    double kv[3][2];
                    for (int l = 0; l < nvf; ++l) {
                        R3 P = vcoord(g.fvert[nvf * kf + l]);
                        mp->set(P.x, P.y, P.z);
                        for (int c = 0; c < nk; ++c) kv[l][c] = GetAny< double >((*pp[side * nl + 1 + c])(s));
                        for (int c = 0; c < nk; ++c) key[side].push_back(kv[l][c]);
                    }
                    for (int l = 0; l < nvf; ++l)    // the vertices of a face must have different values
                        for (int m = l + 1; m < nvf; ++m) {
                            double dlm = 0;
                            for (int c = 0; c < nk; ++c) dlm = max(dlm, fabs(kv[l][c] - kv[m][c]));
                            hmn = min(hmn, dlm);
                        }
                }
        if (!ddm && (L[0].empty() || L[0].size() != L[1].size())) {
            cout << "fvscheme periodic: label " << lab[0] << " : " << L[0].size() << " boundary faces, label " << lab[1]
                 << " : " << L[1].size() << " boundary faces" << endl;
            ExecError("fvscheme periodic: the 2 labels of a pair must have the same number of boundary faces (> 0)");
        }
        const long n = L[1].size();
        if (ddm && (L[0].empty() || L[1].empty())) {    // ddm: no pair in the local mesh, the faces are cut faces
            for (int side = 0; side < 2; ++side) for (size_t q = 0; q < L[side].size(); ++q) { g.flab[L[side][q]] = -111111; ncut++; }
            continue;
        }
        if (!nk) {    // 1D: a point of each label
            if (n != 1 || L[0].size() != 1) ExecError("fvscheme periodic (meshL): one end (one boundary point) by label");
            glue(L[0][0], L[1][0], perm2[0]);
        } else {
            if (hmn < 1e-30) ExecError("fvscheme periodic: the functions of periodic= are the same at 2 vertices of a face (they must identify the points of the 2 borders)");
            const double tol = hmn / 8;    // as the periodic fespaces
            const int nkv = nk * nvf;      // the values of a face
            // the faces of the label 2 sorted by the min of the first function on their vertices
            vector< pair< double, long > > s2(n);
            for (long j = 0; j < n; ++j) {
                double m = 1e300;
                for (int l = 0; l < nvf; ++l) m = min(m, key[1][nkv * j + nk * l]);
                s2[j] = make_pair(m, j);
            }
            sort(s2.begin(), s2.end());
            vector< char > used(n, 0);
            const long n0 = L[0].size();
            for (long i = 0; i < n0; ++i) {
                const double *a = &key[0][nkv * i];
                double amin = 1e300;
                for (int l = 0; l < nvf; ++l) amin = min(amin, a[nk * l]);
                long j = -1;
                int jp = -1;
                for (vector< pair< double, long > >::const_iterator it = lower_bound(s2.begin(), s2.end(), make_pair(amin - tol, -1L));
                     j < 0 && it != s2.end() && it->first <= amin + tol; ++it) {
                    long jj = it->second;
                    if (used[jj]) continue;
                    const double *b = &key[1][nkv * jj];
                    for (int q = 0; q < np && j < 0; ++q) {    // a permutation of the vertices of jj with the same values
                        bool ok = true;
                        for (int l = 0; l < nvf && ok; ++l)
                            for (int c = 0; c < nk && ok; ++c) ok = fabs(a[nk * l + c] - b[nk * perms[q][l] + c]) <= tol;
                        if (ok) { j = jj; jp = q; }
                    }
                }
                const long kf1 = L[0][i];
                if (j < 0 && ddm) { g.flab[kf1] = -111111; ncut++; continue; }    // ddm: its partner is not local
                if (j < 0) {
                    cout << "fvscheme periodic: the face of label " << lab[0] << " at " << g.F[kf1].x << " " << g.F[kf1].y << " "
                         << g.F[kf1].z << " has no face of label " << lab[1] << " with the same values" << endl;
                    ExecError("fvscheme periodic: a face has no corresponding face");
                }
                used[j] = 1;
                glue(kf1, L[1][j], perms[jp]);
            }
            if (ddm) for (long j = 0; j < n; ++j) if (!used[j]) { g.flab[L[1][j]] = -111111; ncut++; }
        }
        if (verbosity > 1 && !mpirank)
            cout << " fvscheme periodic: labels " << lab[0] << " and " << lab[1] << " : " << n << " faces glued" << endl;
    }
    if (ddm && ncut && verbosity > 1) cout << " fvscheme periodic (mpirank " << mpirank << "): " << ncut << " periodic faces without partner in the local mesh: border of the local mesh (-111111)" << endl;
    *mp = smp;
    g.vper.resize(g.nv);
    for (long i = 0; i < g.nv; ++i) g.vper[i] = UF::find(uf, i);
    FreeVol_GeomCount(g);
    if (ord > 1) {    // the gradients with the neighbours on the other side
        if (matgrad) delete matgrad;
        if (d == 2) matgrad = Matgrads((const Mesh *)g.pTh, 2, &g.vper);
        else matgrad = FreeVol_MatgradsLSQ(g);    // 1D, 3D, surface: least squares, the neighbours translated (pshift)
    }
}
 FreeVol_model::~FreeVol_model()
{
    Neq=-1;
    ord=0;
    numflux=-1;
    limiter=0;
    if(matgrad) {delete matgrad; matgrad=0;}
    if(equation) {delete equation; equation=0;}
    if ((!mpirank)&&(verbosity>99)) cout << " destroy FreeVol_model " << this << endl;
}

// ============================================================================
// the arrays of the scripts: FE functions in 1D, 2D or 3D
// ============================================================================
// the dimension of an expression of the script: 2 (FE on a mesh), 3 (mesh3), 1 (meshL), 4 (meshS), 0 otherwise
static int FreeVol_DimOf(const C_F0 &e)
{
    if (BCastTo< pfer >(e)) return 2;
    if (BCastTo< pf3r >(e)) return 3;
    if (BCastTo< pfLr >(e)) return 1;
    if (BCastTo< pfSr >(e)) return 4;
    return 0;
}
static Expression FreeVol_CastFE(const C_F0 &e, int dim)
{
    if (dim == 2) return atype< pfer >()->CastTo(e);
    if (dim == 3) return atype< pf3r >()->CastTo(e);
    if (dim == 4) return atype< pfSr >()->CastTo(e);
    return atype< pfLr >()->CastTo(e);
}
static FreeVol_FE FreeVol_EvalFE(Expression e, int dim, Stack s)
{
    FreeVol_FE fe;
    fe.dim = dim;
    if (dim == 2) fe.f2 = GetAny< pfer >((*e)(s));
    else if (dim == 3) fe.f3 = GetAny< pf3r >((*e)(s));
    else if (dim == 4) fe.fS = GetAny< pfSr >((*e)(s));
    else fe.fL = GetAny< pfLr >((*e)(s));
    return fe;
}

// ============================================================================
// ========== OneOperatorFVMOp for computations as "fluxupdate"     ===========
// ============================================================================
template <int NU>
class  OneOperatorFVMOp : public OneOperator {
    public:
    int cas;
    static basicAC_F0::name_and_type name_param[] ;
    static const int n_name_param =0;
    E_F0 * code(const basicAC_F0 & args) const {
        if((verbosity>9)&&(!mpirank)) cout <<" OneOperatorFVMOp "<<n_name_param << endl;
        Expression *nargs = new Expression[n_name_param];
        args.SetNameParam(n_name_param,name_param,nargs);
        array<const E_Array *,NU> peaU;
        for(int i=0; i<NU;++i){
            int j = args.size()-NU+i;
            peaU[i] =  dynamic_cast<const E_Array *>(args[j].LeftValue());
            ffassert(peaU[i]);
            ffassert(peaU[0]->size()==peaU[i]->size());
        }
        return new Op(cas,nargs,args[0].LeftValue(),peaU);
    }

    OneOperatorFVMOp():// CFLUX (FVM,[u],[up],[uBC]);//  NU=3
    OneOperator(atype<R>(),atype<FreeVol *>(), atype<E_Array>(),atype<E_Array>(),atype<E_Array>()),cas(0){ ffassert(NU==3);}

    class Op : public E_F0{
        public:
        Expression *nargs;
        int cas;
        int dim;    // dimension of the arrays: 1 (meshL), 2 (mesh), 3 (mesh3), 4 (meshS)
        Expression eFVM;
        array<const E_Array *,NU> peaU;
        array<vector<Expression>,NU>  eU;

        Op(int kas,Expression *nnargs,Expression FVM, array<const E_Array *,NU> & eaU)
        : cas(kas),nargs(nnargs),eFVM(FVM),peaU(eaU){
            int Neq = peaU[0]->size();
            dim = FreeVol_DimOf((*peaU[0])[0]);
            if (!dim) CompileError("fluxupdate: the arrays must be FE functions on a meshL, a mesh, a mesh3 or a meshS");
            for(int i=0;i<Neq;++i){
                for(int j=0; j<NU;++j){
                    if (FreeVol_DimOf((*peaU[j])[i]) != dim)
                        CompileError("fluxupdate: all the arrays must be FE functions on meshes of the same dimension");
                    eU[j].push_back( FreeVol_CastFE((*peaU[j])[i], dim));
                }
            }
        }
        AnyType operator()(Stack s)  const {
            FreeVol * pVF = GetAny< FreeVol*>((*eFVM)(s));
            // a fvscheme declared without definition: fvscheme FV; then fluxupdate(FV, ...)
            if (!pVF || !pVF->FVM)
                ExecError("fluxupdate: fvscheme not initialized, use fvscheme FV([V1,V2], eq=...) or resetfvscheme");
            if (pVF->FVM->geom.fedim != dim)
                ExecError("fluxupdate: the arrays are not of the dimension of the fvscheme (meshL 1D, mesh 2D, mesh3 3D, meshS surface)");
            {   // the mesh of the unknowns: a new mesh since the definition (adaptmesh, ...)
                FreeVol_FE u0 = FreeVol_EvalFE(eU[0][0], dim, s);
                if (u0.x() && u0.mesh() != pVF->FVM->geom.pTh)
                    FreeVol_MeshChanged(pVF, u0.mesh(), s);
            }
            FreeVol_model *pFVM = pVF->FVM;
            int Neq = pFVM->Neq;
            ffassert( Neq == peaU[0]->size() );
            array<KN<KN_d>,NU> U;
            for(int j=0; j<NU;++j)
              U[j].resize(Neq);
            long dimcomp=0;
            for(int i=0; i<Neq;++i)
            {
                for(int j=0; j<NU;++j){
                    FreeVol_FE uij = FreeVol_EvalFE(eU[j][i], dim, s);
                    if(uij.x() ==0) {
                        cout << " Unset FE "<< j << " maybe you need to initialize ur" << endl;
                        ffassert(0);
                    }
                    if (uij.mesh() != pFVM->geom.pTh)
                        ExecError("fluxupdate: all the arrays ([u], [ur], [uBC]) must be on the mesh of the unknowns (after adaptmesh: ur = 0; uBC = ...;)");
                    if (dimcomp==0) dimcomp=uij.NbOfNodes();
                    else ffassert( uij.NbOfNodes() == dimcomp);
                    //dimcomp=nt for P0
                    U[j][i].set( (*uij.x())(SubArray(dimcomp,uij.comp(),uij.N())));
                }
            }
            // U[0] vector of unknowns (input)
            // U[1] vector of increments of unknows (in fact num fluxes) to be computed
            // U[2] vector of Dirichlet boundary conditions
            return pFVM->computedtFlux(U[0],U[1],U[2]);
        }

        operator aType () const { return atype<R>();}

    };
};

template<int NU>
basicAC_F0::name_and_type  OneOperatorFVMOp<NU>::name_param[]= {};

// ============================================================================
// ========== Registry of the models (eq="advection", ...)          ===========
// ============================================================================
// the table is in a function: built at its first use, whatever the order of the initializations
static map< string, FreeVol_Creator > &FreeVol_Registry() {
    static map< string, FreeVol_Creator > reg;
    return reg;
}

void FreeVol_RegisterModel(const string &eq, FreeVol_Creator creator) {
    FreeVol_Registry()[eq] = creator;
    if((verbosity>1)&&(!mpirank)) cout << " FreeVol: model \"" << eq << "\" registered" << endl;
}

// the plugin of the model eq is "FreeVol_" + eq (ex. FreeVol_advection for eq="advection"):
// loaded at the first use of the equation, so load "FreeVol" is enough
bool load(string ss);    // the load of FreeFEM (load.cpp)

FreeVol *FreeVol_CreateModel(FreeVol *a, const string &eq, const vector< FreeVol_FE > &V,
                             long order, long numflux, KN<long> labelBC, long limiter,
                             KN<double> parameters, KN<long> intparameters, bool rebuild,
                             const void *dual, int nbcperiodic, Expression *periodic, Stack s) {
    map< string, FreeVol_Creator >::const_iterator m = FreeVol_Registry().find(eq);
    if (m == FreeVol_Registry().end()) {
        // not a load during the initialization of a plugin (list of the init functions in use)
        load("FreeVol_" + eq);
        m = FreeVol_Registry().find(eq);
    }
    if (m == FreeVol_Registry().end()) {
        cout << "FreeVol: unknown equation eq=\"" << eq << "\" (plugin FreeVol_" << eq << " not found); known equations:";
        for (m = FreeVol_Registry().begin(); m != FreeVol_Registry().end(); ++m) cout << " \"" << m->first << "\"";
        cout << endl;
        ExecError("FreeVol: unknown equation");
    }
    FreeVol_model *fvm = m->second(V, order, numflux, labelBC, limiter, parameters, intparameters, dual);
    if (nbcperiodic) {
        if (!fvm->PeriodicOK()) { delete fvm; ExecError("fvscheme: periodic= not yet with this model (dual mesh: advectiondm, igddm, swtopodm, eulerdm, bbmdm)"); }
        fvm->SetPeriodic(nbcperiodic, periodic, s);
    }
    FreeVol_Params *par = new FreeVol_Params;
    par->eq = eq;
    par->V = V;
    par->order = order; par->numflux = numflux; par->limiter = limiter;
    par->labelBC.resize(labelBC.N()); par->labelBC = labelBC;
    par->parameters.resize(parameters.N()); par->parameters = parameters;
    par->intparameters.resize(intparameters.N()); par->intparameters = intparameters;
    par->rebuild = rebuild;
    par->dual = dual;
    par->nbcperiodic = nbcperiodic;
    par->periodic = periodic;
    a->destroy();    // a fvscheme can be defined again (resetfvscheme)
    a->FVM = fvm;
    a->par = par;
    a->pThref = V[0].meshrc();
    a->pThref->increment();
    return a;
}

void FreeVol_MeshChanged(FreeVol *a, const void *pThnew, Stack s) {
    if (!a->par->rebuild)
        ExecError("fluxupdate: the mesh has changed since the definition of the fvscheme (adaptmesh?), call resetfvscheme(FV, [V1,V2], eq=..., ...) after the change of mesh (or rebuild=true)");
    // the velocity must be on the new mesh (recomputed after adaptmesh: V1 = ...)
    for (size_t i = 0; i < a->par->V.size(); ++i)
        if (!a->par->V[i].x() || a->par->V[i].mesh() != pThnew)
            ExecError("fluxupdate: the mesh has changed, but the velocity of the fvscheme is not on the new mesh: compute it again after adaptmesh (ex. V1 = ...; V2 = ...;)");
    FreeVol_Params p = *a->par;    // a copy: CreateModel deletes a->par
    FreeVol_CreateModel(a, p.eq, p.V, p.order, p.numflux, p.labelBC, p.limiter,
                        p.parameters, p.intparameters, p.rebuild, p.dual, p.nbcperiodic, p.periodic, s);
    if ((verbosity) && (!mpirank)) cout << " fvscheme rebuilt on the new mesh (nt = " << a->FVM->geom.nt << ")" << endl;
}

// ============================================================================
// ========== OneOperatorFreeVol (for FV <- [V1, V2, ...]) ===========
// ============================================================================
class  OneOperatorFreeVol : public OneOperator {
    // FreeVol *, FreeVol *,E_Array*
public:
    typedef FreeVol * R;
    typedef FreeVol * A;
    typedef E_Array  B;

    static basicAC_F0::name_and_type name_param[] ;
    static const int n_name_param =9;
    aType t0, t1;
    class CODE: public E_F0 {
    public:
        static const int NMax = 100;
        int N ;
        int dim;    // the dimension, given by the FE functions: 1 (meshL), 2 (mesh), 3 (mesh3)
        Expression a0,pfers[NMax];
        Expression edual;    // the dual mesh, fvscheme FV(Thstar, [V1,V2], ...), 0 if not given
        Expression *nargs;
        int nbcperiodic;     // periodic=[[l1,f1],[l2,f2], ...]: the number of pairs, and their expressions
        Expression *periodic;
        long arg(int i,Stack stack,long a) const{ return nargs[i] ? GetAny<long>( (*nargs[i])(stack) ): a;}
        KN<double>* arg(int i,Stack stack,KN<double>* a) const{ return nargs[i] ? GetAny<KN<double>*>( (*nargs[i])(stack) ): a;}
        string * arg(int i,Stack stack,string * a) const{ return nargs[i] ? GetAny<string *>( (*nargs[i])(stack) ): a;}
        KN<long>* arg(int i,Stack stack,KN<long>* a) const{ return nargs[i] ? GetAny<KN<long>*>( (*nargs[i])(stack) ): a;}

        CODE(Expression* nnargs,Expression aa0, const B* ppfers, Expression eedual=0) {
            nargs=nnargs;
            edual=eedual;
            N =ppfers->nbitem();
            a0=aa0;
            ffassert(N<100);// less the 100 equation!!!
            dim = FreeVol_DimOf((*ppfers)[0]);
            for(int i=0; i< N;++i)
                pfers[i]=FreeVol_CastFE((*ppfers)[i], dim);
            // periodic= : as for a fespace, [label, f] in 2D (and on a surface), [label, f1, f2] in 3D, [label] in 1D
            nbcperiodic = 0; periodic = 0;
            GetPeriodic(dim == 1 ? 1 : (dim == 3 ? 3 : 2), nargs[8], nbcperiodic, periodic);
        }
        AnyType operator()(Stack s)  const
        {
            A a =GetAny<A>((*a0)(s));
            long order=arg(0,s,2L);//2 by default
            string *eq=arg(1,s,(string*) 0);//empty string by default
            KN<long> labelBCdef(1);
            labelBCdef[0] = 1;
            KN<long> labelBC = *(arg(2,s,&labelBCdef));//1 by default
            long numflux = arg(3,s,-99L);//-99 means undefined, default value has to be defined in the FreeVol_model separate plugin file
            long limiter = arg(4,s,1L);//1 by default
            KN<double> parametersdef(1);
            parametersdef[0]=0.;
            KN<double> parameters=*(arg(5,s,&parametersdef));//0. by default
            KN<long> intparametersdef(1);
            intparametersdef[0]=0;
            KN<long> intparameters=*(arg(6,s,&intparametersdef));//0 by default
            bool rebuild = nargs[7] ? GetAny<bool>((*nargs[7])(s)) : true;    // after a change of mesh
            if ((!eq)) {cout << "error: equation type needs to be defined by eq=" << endl;ffassert(0);}
            if((verbosity)&&(!mpirank)){
                cout << "FreeVol ";
                cout << "eq : " << *eq;
                cout << ", order " << order << ", dimension " << dim <<endl;
            }
            // the FE functions given to fvscheme (the velocity for the advection)
            vector< FreeVol_FE > V(N);
            for(int i=0; i<N; ++i) V[i] = FreeVol_EvalFE(pfers[i], dim, s);
            // the dual mesh (its type is known by the dimension, checked at the compilation)
            const void *dual = 0;
            if (edual) {
                if (dim == 1) dual = GetAny<dualmeshL *>((*edual)(s));
                else if (dim == 2) dual = GetAny<dualmesh *>((*edual)(s));
                else if (dim == 4) dual = GetAny<dualmeshS *>((*edual)(s));
                else dual = GetAny<dualmesh3 *>((*edual)(s));
                if (!dual) ExecError("fvscheme: the dual mesh is not defined");
            }
            a = FreeVol_CreateModel(a,*eq,V,order,numflux,labelBC,limiter,parameters,intparameters,rebuild,dual,
                                    nbcperiodic,periodic,s);
            return a;
        }
        aType t0,t1; //  return type  type of f,  f(t1, t2)

    }; // End of class CODE
    E_F0 * code(const basicAC_F0 & args) const
    {
        if((verbosity>5)&&(!mpirank)) cout <<" OneOperatorFreeVol "<<n_name_param << endl;
        Expression *nargs = new Expression[n_name_param];   // an array by instruction
        args.SetNameParam(n_name_param,name_param,nargs);
        const B* b= dynamic_cast<const B*>(args[1].LeftValue());// Array of FE functions
        int N = b->nbitem();
        int dim = N ? FreeVol_DimOf((*b)[0]) : 0;
        if (!dim) CompileError("fvscheme: [V1, ...] must be FE functions on a meshL (1D), a mesh (2D), a mesh3 (3D) or a meshS (surface)");
        for(int i=0; i< N;++i)
            if (FreeVol_DimOf((*b)[i]) != dim)
                CompileError("fvscheme: all the FE functions of [V1, ...] must be on meshes of the same dimension");

        return  new CODE(nargs,t0->CastTo(args[0]),b);}

    OneOperatorFreeVol():
      OneOperator(map_type[typeid(R).name()],map_type[typeid(A).name()],map_type[typeid(B).name()]),
      t0( map_type[typeid(A).name()] ),t1(map_type[typeid(B).name()] ) {}

};
basicAC_F0::name_and_type  OneOperatorFreeVol::name_param[]= {
    {  "order", &typeid(long) },
    {  "eq", &typeid(string *) },
    {  "labelBC", &typeid(KN<long>*) },
    {  "numflux", &typeid(long) },
    {  "limiter", &typeid(long) },
    {  "parameters", &typeid(KN<double>*) },
    {  "intparameters", &typeid(KN<long>*) },
    {  "rebuild", &typeid(bool) },    // after a change of mesh: build the model again (default) or stop
    {  "periodic", &typeid(E_Array) }    // periodic boundary conditions (the syntax of a fespace)
};

// fvscheme FV(Thstar, [V1, V2, ...], eq=..., ...): with the dual mesh Thstar built in the script (plugin fvdualmesh:
// meshdualL Thstar = builddualmesh(ThL) in 1D, meshdual in 2D, meshdual3 in 3D), given to the model
// the types of the plugin are not known here (only their names): an operator with an ellipsis, of lower
// priority than OneOperatorFreeVol (FV <- [V1, ...]), the arguments checked at the compilation
class  OneOperatorFreeVolDual : public OneOperator {
public:
    typedef FreeVol * R;
    typedef FreeVol * A;
    typedef E_Array  B;
    aType t0;
    // the dimension of the dual mesh of the type t (1 meshdualL, 2 meshdual, 3 meshdual3, 4 meshdualS: as
    // FreeVol_DimOf), 0 otherwise
    static int DualDim(aType t) {
        const char *nm[4] = {typeid(dualmeshL *).name(), typeid(dualmesh *).name(), typeid(dualmesh3 *).name(), typeid(dualmeshS *).name()};
        for (int d = 0; d < 4; ++d) {
            map<const string, basicForEachType *>::const_iterator i = map_type.find(nm[d]);
            if (i != map_type.end() && i->second == t) return d+1;
        }
        return 0;
    }
    E_F0 * code(const basicAC_F0 & args) const
    {
        const B* b = args.size()==3 ? dynamic_cast<const B*>(args[2].LeftValue()) : 0;// Array of FE functions
        if (!b) CompileError("fvscheme: fvscheme FV([V1, ...], ...) or fvscheme FV(Thstar, [V1, ...], ...)");
        int ddim = DualDim(args[1].left());
        if (!ddim) CompileError("fvscheme FV(Thstar, [V1, ...], ...): Thstar must be a dual mesh (meshdualL, meshdual, meshdual3 or meshdualS, builddualmesh)");
        int N = b->nbitem();
        int dim = N ? FreeVol_DimOf((*b)[0]) : 0;
        if (!dim) CompileError("fvscheme: [V1, ...] must be FE functions on a meshL (1D), a mesh (2D), a mesh3 (3D) or a meshS (surface)");
        for(int i=0; i< N;++i)
            if (FreeVol_DimOf((*b)[i]) != dim)
                CompileError("fvscheme: all the FE functions of [V1, ...] must be on meshes of the same dimension");
        if (ddim != dim) CompileError("fvscheme FV(Thstar, [V1, ...], ...): the dual mesh is not of the dimension of [V1, ...] (meshdualL 1D, meshdual 2D, meshdual3 3D, meshdualS surface)");
        Expression *nargs = new Expression[OneOperatorFreeVol::n_name_param];   // an array by instruction
        args.SetNameParam(OneOperatorFreeVol::n_name_param,OneOperatorFreeVol::name_param,nargs);
        return new OneOperatorFreeVol::CODE(nargs,t0->CastTo(args[0]),b,args[1].left()->CastTo(args[1]));
    }
    OneOperatorFreeVolDual():
      OneOperator(map_type[typeid(R).name()],ArrayOfaType(map_type[typeid(A).name()],true)),
      t0( map_type[typeid(A).name()] ) { pref = -1;}    // FV <- [V1, ...] first
};

// ============================================================================
// ========== registration of the operators in FreeFEM ========================
// ============================================================================
// in the kernel of FreeFEM (no load "FreeVol"): called at the start by msh3_Load_Init (msh3.cpp), after
// Load_Init_fvdualmesh (fvscheme FV(Thstar, ...) uses the types of the dual meshes); the models (FreeVol_<eq>)
// are plugins of plugin/seq, loaded by fvscheme at their first use
void Load_Init_FreeVol() {
    if (verbosity && !mpirank) cout << "FreeVol ";// a kernel module: its name in the line " Load: lg_fem ..." (lg.ypp)

    // 1. utility functions: MatVFD, MatVFM01, OrderVF (2D), barycentermesh (1D, 2D, 3D, surface), splitpbface (3D)
    Global.Add("MatVFD", "(", new OneOperator1s_<newpMatrice_Creuse<R> , const Mesh *>  (Mat_VFD));
    Global.Add("MatVFD", "(", new OneOperator2s_<newpMatrice_Creuse<R> , const Mesh *,long>  (Mat_VFD));
    Global.Add("MatVFM01", "(", new OneOperator1s_<newpMatrice_Creuse<R> , const Mesh *>  (Mat_VFM01));
    Global.Add("OrderVF", "(", new OneOperator3_<KN<double>* , const Mesh *,KN<double> *,long >  (OrderVF));
    // barycentermesh(Th [, owned=D[]]) (mesh), barycentermesh(Th [, method] [, owned=D[]]) (mesh3)
    Global.Add("barycentermesh", "(", new BarycenterMesh_OneOp<Mesh>);
    Global.Add("barycentermesh", "(", new BarycenterMesh_OneOp<Mesh3>);
    Global.Add("barycentermesh", "(", new BarycenterMesh_OneOp<Mesh3>(1));
    Global.Add("splitpbface", "(", new OneOperator1_<pmesh3, pmesh3, E_F_F0_Add2RC<pmesh3, pmesh3> >(SplitPbFace));
    Global.Add("barycentermesh", "(", new BarycenterMesh_OneOp<MeshL>);
    Global.Add("barycentermesh", "(", new OneOperator1_<pmeshS, pmeshS, E_F_F0_Add2RC<pmeshS, pmeshS> >(BarycenterMeshS));

    // 2. the type FreeVol*, the keyword fvscheme
    Dcl_Type< FreeVol * >(InitP< FreeVol >, Destroy< FreeVol >);
    zzzfff->Add("fvscheme",atype<FreeVol*>());
    // 3. definition (fvscheme FV([V1,...], ...)) and new definition (resetfvscheme)
    TheOperators->Add("<-", new OneOperatorFreeVol, new OneOperatorFreeVolDual);
    Global.Add("resetfvscheme","(",new OneOperatorFreeVol, new OneOperatorFreeVolDual);

    // 4. the computations
    Global.Add("fluxupdate","(",new OneOperatorFVMOp<3>());

}
