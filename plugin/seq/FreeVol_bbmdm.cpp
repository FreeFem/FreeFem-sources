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
// Under Linux (with FreeFEM++), compile into a plugin with
// ff-c++ -shared -fPIC FreeVol_bbmdm.cpp -I$FREEFEMPP_DIR/include -L$FREEFEMPP_DIR/lib FreeVol.so
// or simply ff-c++ -shared -fPIC FreeVol_bbmdm.cpp FreeVol.so
// SUMMARY : ...
// LICENSE : LGPLv3
// ORG     : LJLL Universite Pierre et Marie Curie, Paris, FRANCE
// AUTHORS : ...
// E-MAIL  : ...
/* ---------------------------------------------------------

   the hyperbolic part of the BBM-BBM (Boussinesq) system on the dual mesh, for a finite volume / finite element
   method:
     A_BBM dE/dt + div([F(E),G(E)]) = 0,  A_BBM = diag(I - b Delta, I - d Delta, I - d Delta),
     E = [eta,u,v], F(E) = ((1+eta) u, eta + |u|^2/2, 0), G(E) = ((1+eta) v, 0, eta + |u|^2/2)
   this model gives R = div([F(E),G(E)]) by the finite volume method on the control volumes (fluxupdate): the
   script solves then A_BBM W = -R by P1 finite elements on the same mesh (the unknowns are P1: one value per
   vertex = per control volume) and updates E (see the examples in freevol_dualmesh/freevol_bbm_dual)
   unknown E is P1 (one value by vertex), the control volumes are the cells of the dual mesh of the mesh of the
   unknowns, built in the script and given to fvscheme; the method is given by the type of the dual mesh:
   1D (meshL):  meshdualL Thstar = builddualmesh(Th), the median dual mesh, fvscheme FV(Thstar, [eta,u], eq="bbmdm", ...)
   2D (mesh):   meshdual Thstar = builddualmesh(Th), the dual mesh of F. Bouchut, FV(Thstar, [eta,u,v], ...)
   3D (mesh3):  meshdual3 Thstar = builddualmesh(Th), the median dual mesh, FV(Thstar, [eta,u,v,w], ...)
   surface (meshS): meshdualS Thstar = builddualmesh(Th), the median dual mesh, FV(Thstar, [eta,u,v,w], ...), the
     velocity tangent (to the control volume: the state of the neighbour turned into its plane on each interface,
     the velocity flux turned back; a state at rest stays at rest: SurfDefect with P = eta + |u|^2/2)
   the eigenvalues of the jacobian of F(E).N: u.N - c, 0 (d-1 times), u.N + c, with c = sqrt(1+eta), 1+eta > 0
   second-order in space by slope reconstruction (the limited slopes of eta and of each component of u)
   numflux = 0 : HLL (default), numflux = 1 : Rusanov
   labelBC = 0 : Dirichlet, 1 : Neumann, 2 : Wall (u.N = 0)
   periodic= : the control volumes of the linked vertices are one control volume (as advectiondm, igddm, ...)

   --------------------------------------------------------*/

// *INDENT-OFF* //
//ff-c++-LIBRARY-dep:
//ff-c++-cpp-dep:
// *INDENT-ON* //

#include "FreeVolDualMesh.hpp"  // FreeVol.hpp, the dual meshes (fvdualmesh.hpp), the base class FreeVol_DualModel

// the hyperbolic part of the BBM-BBM system over the dual mesh (P1 unknowns), 1D (meshL), 2D (mesh), 3D (mesh3),
// surface (meshS)
// the unknowns: U[0] = eta, U[1..d] = u (d components); the fluxes of FreeVol_bbm.cpp
class FreeVol_BBMDM: public FreeVol_DualModel
{
public:
    int d;     // dimension, d components of the velocity
    FreeVol_BBMDM(const dualmesh &dm, const vector< FreeVol_FE > &Vfe,int oord,int snumflux,KN<long> labelBCC,int limiterr,KN<double> parameterss,KN<long> intparameterss)
    : FreeVol_DualModel(dm), d(0)
    { init(Vfe,oord,snumflux,labelBCC,limiterr,parameterss,intparameterss); }
    FreeVol_BBMDM(const dualmeshN &dm, const vector< FreeVol_FE > &Vfe,int oord,int snumflux,KN<long> labelBCC,int limiterr,KN<double> parameterss,KN<long> intparameterss)
    : FreeVol_DualModel(dm), d(0)
    { init(Vfe,oord,snumflux,labelBCC,limiterr,parameterss,intparameterss); }

    void init(const vector< FreeVol_FE > &Vfe,int oord,int snumflux,KN<long> labelBCC,int limiterr,KN<double> parameterss,KN<long> intparameterss){
        int nU = Vfe.size();
        int fe = nU ? Vfe[0].dim : 0;// 1 meshL, 2 mesh, 3 mesh3, 4 meshS
        d = (fe == 4) ? 3 : fe;// surface (meshS): 3 components of the velocity, tangent to the surface
        if (fe < 1 || fe > 4 || nU != d+1)
            ExecError("fvscheme bbmdm: the unknowns are [eta,u] in 1D (meshL), [eta,u,v] in 2D (mesh), [eta,u,v,w] in 3D (mesh3) and [eta,u,v,w] on a surface (meshS)");
        for (int c = 0; c < nU; ++c) {
            if (!Vfe[c].x()) { cout << " Sorry unknown " << c+1 << " is unset "<< endl; ffassert(0);}
            if (Vfe[c].dim != fe || Vfe[c].mesh() != Vfe[0].mesh()) ExecError("fvscheme bbmdm: the unknowns must be on the same mesh");
        }
        const FreeVol_FE &f = Vfe[0];
        int neq = d+1;//defines the number of equations (unknowns) of the system
        set(neq,oord,snumflux,f,labelBCC,"bbmdm",limiterr,parameterss,intparameterss);
        if (f.NbOfDF() / f.N() != geom.nv || f.MaxNbDFPerElement() / f.N() != (fe == 4 ? 3 : d+1))
            ExecError("fvscheme bbmdm: the unknowns must be P1");
        CheckDual("fvscheme bbmdm");
    }//end of init

    // Flux F(E).N = ( (1+eta) u.N , (eta + |u|^2/2) N )
    void Flux(long m2LR,const R3 &N,const double *U,double *F) const {
        double un = 0., u2 = 0.;
        for (int c = 0; c < d; ++c) { un += U[1+c]*N[c]; u2 += U[1+c]*U[1+c]; }
        F[0] = (1.+U[0])*un;
        for (int c = 0; c < d; ++c) F[1+c] = (U[0] + 0.5*u2)*N[c];
    }
    // the eigenvalues: u.N - c, 0 (d-1 times), u.N + c, c = sqrt(1+eta)
    void lambda(long m2LR,const R3 &N,const double *U,double *l) const {
        double un = 0.;
        for (int c = 0; c < d; ++c) un += U[1+c]*N[c];
        if (1.+U[0] <= 0.) ExecError("FreeVol bbmdm: 1+eta <= 0 (the system is not hyperbolic)");
        double cs = sqrt(1.+U[0]);
        for (int j = 0; j < Neq; ++j) l[j] = 0.;
        l[0] = un - cs;
        l[d] = un + cs;
    }
    // the limited slopes gU[j][3*i+c] in the control volumes: the centered slopes of eta and of each component of
    // u, tangent to the physical boundary, limited (limiter)
    void LimitedSlopes(KN_d *U, KN<double> *gU) const {
        const long nv = DM().nv;
        KN<double> w(nv), alpha(nv);
        for(int j=0; j<Neq; ++j) {
            for(long i=0; i<nv; ++i) w[i] = U[j][i];
            Grad(w,gU[j]);// centered slopes in the control volumes
            BdrySlope(gU[j],1L);
            SlopeLimiterVF(w,gU[j],alpha,limiter);
            for(long k=0; k<3*nv; ++k) gU[j][k] *= alpha[k/3];
        }
    }

    // the scheme on the dual mesh: the flux balance of each control volume and the time step (CFL = 1)
    bool PeriodicOK() const { return true; }// periodic= (PSkip, PeriodicU, PeriodicUp, FreeVolDualMesh.hpp)
    double computedtFlux(KN_d *U,KN_d *Up, KN_d *uBC) const {
        CheckDual("fluxupdate bbmdm");
        PeriodicU(U);// periodic: the same values in the control volumes of a class
        const dualmeshN &D = DM();
        const long nv=D.nv, npe=D.npe, nde=D.nde;
        if (surf()) SurfU(U);// surface: the velocity of each control volume in its plane
        double maxspeed;
        for(int j=0; j<Neq; ++j) Up[j]=0.;
        //left and right states and fluxes for an interface
        double Ul[Neqmax],Ur[Neqmax],phie[Neqmax],UBCl[Neqmax];
        vector< KN<double> > gU(Neq);// the slopes in the control volumes
        if(ord>1) LimitedSlopes(U,&gU[0]);
        KN<long> cut;// the control volumes cut by the border of the local mesh (domain decomposition): not in dt
        DdmCutCV(cut);
        KN<double> sumf(dual2D() ? 0 : nv);// 1D, 3D: sum on the interfaces of the control volume of area*speed
        if (!dual2D()) sumf=0.;
        double dt=1.e4;
        for (long m=0;m<nde;++m){//loop on the interfaces of the dual mesh
            if (PSkip(m)) continue;// periodic: a boundary piece inside a control volume (no flux)
            long ivL=D.cvLR[2*m],ivR=D.cvLR[2*m+1];
            R3 N(D.normal[3*m],D.normal[3*m+1],D.normal[3*m+2]);
            GetU(m,ivL,U,&gU[0],Ul);
            if (m<npe) {//if interface is internal
                GetU(m,ivR,U,&gU[0],Ur);
                if (surf()) SurfLR(ivL,ivR,N,Ul,Ur);// surface: the states and N in the plane of ivL
                NFlux(2*m,2*m+1,N,Ul,Ur,maxspeed,phie);// numerical flux
            } else {//boundary piece: uBC (P1) at its centroid
                long b=3*(m-npe);
                for(int j=0;j<Neq;++j){
                    UBCl[j]=0.;
                    for(int l=0;l<3;++l) UBCl[j]+=D.bweight[b+l]*uBC[j][D.bvert[b+l]];
                }
                if (surf()) SurfLR(ivL,ivL,N,Ul,UBCl);// surface: the states and N in the plane of ivL
                NFlux_BC(2*m,D.dbelab[m-npe],N,Ul,maxspeed,phie,UBCl);
            }
            double le=D.area[m];
            if (dual2D()) dt=DtEdge(dt,m,npe,ivL,ivR,cut,D.cvvol,le,maxspeed);// 2D: by dual edge
            else { sumf[ivL]+=le*maxspeed; if(m<npe) sumf[ivR]+=le*maxspeed; }
            // distribution of the fluxes to the control volumes
            double phier[Neqmax];// the flux for ivR: phie, on a surface its velocity part turned into the plane of ivR
            for(int j=0; j<Neq;++j) phier[j] = phie[j];
            if (surf() && m<npe) RotCV(ivL,ivR,phier+1);
            for(int j=0; j<Neq;++j){
                Up[j][ivL] += phie[j]*le*(1./D.cvvol[ivL]);
                if(m<npe) Up[j][ivR] -= phier[j]*le*(1./D.cvvol[ivR]);//if interface is internal
            }
        }
        if (!dual2D())// 1D, 3D: min on the control volumes of volume/(sum on its interfaces of area*speed)
            for(long i=0;i<nv;++i) if(!cut[i]) dt=min(dt,D.cvvol[i]/(sumf[i]+1.e-20));
        if (surf()) {// surface: a state at rest (eta constant, u = 0) stays at rest: P = eta + |u|^2/2
            KN<double> P(nv);
            for(long i=0;i<nv;++i) P[i] = U[0][i] + 0.5*(U[1][i]*U[1][i] + U[2][i]*U[2][i] + U[3][i]*U[3][i]);
            SurfDefect(Up,P);
        }
        PeriodicUp(Up);// periodic: the flux balance of the union of the control volumes of a class
        return dt;
    }//end of computedtFlux
    // numerical flux of an interior face: numflux = 0 HLL, 1 Rusanov
    void NFlux(long m2LRl,long m2LRr,const R3 &Nn,const double *Ul,const double *Ur,double &speed,double *phi) const {
        double Fr[Neqmax],Fl[Neqmax];
        if(numflux == 0){// HLL
            double sl = min(lambdamin(m2LRl,Nn,Ul),lambdamin(m2LRr,Nn,Ur));
            double sr = max(lambdamax(m2LRl,Nn,Ul),lambdamax(m2LRr,Nn,Ur));
            speed=max(abs(sl),abs(sr));
            Flux(m2LRl,Nn,Ul,Fl);
            Flux(m2LRr,Nn,Ur,Fr);
            for(int j=0; j<Neq;++j)
                phi[j] = (sl>=0) ? Fl[j] : ((sr<=0) ? Fr[j] : (sr*Fl[j] - sl*Fr[j] + sl*sr*(Ur[j]-Ul[j]))/(sr-sl+1.e-10));
        }
        else if(numflux == 1){// Rusanov
            double cRus = max(absvp(m2LRl,Nn,Ul),absvp(m2LRr,Nn,Ur));
            speed=cRus;
            Flux(m2LRl,Nn,Ul,Fl);
            Flux(m2LRr,Nn,Ur,Fr);
            for(int j=0; j<Neq;++j)
                phi[j] = 0.5*((Fr[j]+Fl[j]) - cRus*(Ur[j]-Ul[j]));
        }
        else ExecError("FreeVol bbmdm: numflux not defined");
    }
    // numerical flux of a boundary face: labelBC = 0 Dirichlet (uBC), 1 Neumann (the default), 2 wall
    void NFlux_BC(long m2LR,int labelement,const R3 &Nn,const double *UL,double &speed,double *phi, const double *UBCL) const {
        int choice_BC = 1;// 0 Dirichlet, 1 Neumann(default), 2 Wall
        for(int i=0;i<labelBC.n/2;i++)
            if(labelement==labelBC[2*i]) choice_BC = labelBC[2*i+1];
        double UR[Neqmax];// the state outside
        if(choice_BC == 0){
            for (int j = 0; j < Neq; ++j) UR[j]=UBCL[j];
        } else if(choice_BC == 1){
            for (int j = 0; j < Neq; ++j) UR[j]=UL[j];
        } else if(choice_BC == 2){// wall: the normal velocity reversed, the tangential velocity unchanged
            UR[0] = UL[0];
            Reflect(d,Nn,1.,UL+1,UR+1);// h = 1: the velocity itself
        } else {cout<<"choice_BC = "<<choice_BC<<" is not defined for bbmdm"<<endl;ExecError("FreeVol bbmdm: labelBC not defined");}
        NFlux(m2LR,m2LR,Nn,UL,UR,speed,phi);
    }
    ~FreeVol_BBMDM() {if(verbosity>99)  cout << " delete FreeVol_BBMDM "<< this << endl;}
};

// creation of the model for fvscheme FV(Thstar, [eta,u,v], eq="bbmdm", ...) (see the registry in FreeVol.cpp)
static FreeVol_model *FreeVol_BBMDM_Create(const vector< FreeVol_FE > &V, long order, long numflux,
                                           KN<long> labelBC, long limiter, KN<double> parameters,
                                           KN<long> intparameters,
                                           const void *dual) {
    // the dual mesh built in the script: a dualmeshL* (1D), a dualmesh* (2D), a dualmesh3* (3D), given to fvscheme
    // FV(Thstar, [eta,u,v], ...), or found from the mesh of [eta,u,v]: fvscheme FV([eta,u,v], ...)
    dual = FreeVol_DualModel::FindDual(dual, V, "bbmdm", "[eta,u,v]");
    if (numflux == -99) numflux = 0;    // HLL by default
    if ((verbosity) && (!mpirank)) {
        for (int i = 0; i < labelBC.n / 2; i++) {
            if (labelBC[2 * i + 1] == 0) cout << "on boundary " << labelBC[2 * i] << " labelBC=0 : Dirichlet BC" << endl;
            else if (labelBC[2 * i + 1] == 1) cout << "on boundary " << labelBC[2 * i] << " labelBC=1 : Neumann BC" << endl;
            else if (labelBC[2 * i + 1] == 2) cout << "on boundary " << labelBC[2 * i] << " labelBC=2 : Wall BC" << endl;
            else cout << "on boundary " << labelBC[2 * i] << " labelBC=" << labelBC[2 * i + 1] << " is not defined" << endl;
        }
        if (numflux == 0) cout << "numflux = 0 : HLL" << endl;
        else if (numflux == 1) cout << "numflux = 1 : Rusanov" << endl;
        if (limiter == 0) cout << "limiter = 0 : no limiter is used" << endl;
        else if (limiter == 1) cout << "limiter = 1 : maximum principle type" << endl;
        else if (limiter == 2) cout << "limiter = 2 : minmod" << endl;
        else if (limiter == 3) cout << "limiter = 3 : Sweby" << endl;
        else if (limiter == 4) cout << "limiter = 4 : Van Albada type" << endl;
        else cout << "limiter = " << limiter << endl;
    }
    // a numerical flux not defined for bbmdm: stop (whatever the verbosity)
    if (numflux < 0 || numflux > 1) {
        cout << "numflux = " << numflux << " is not defined for bbmdm (0 HLL, 1 Rusanov)" << endl;
        ExecError("FreeVol bbmdm: numflux not defined");
    }
    // the dual mesh given to fvscheme: 2D the dual mesh of F. Bouchut (meshdual), 1D, 3D the median dual mesh
    // (meshdualL, meshdual3)
    int d = V.size() ? V[0].dim : 2;
    if (d == 2)
        return new FreeVol_BBMDM(*(const dualmesh *)dual, V, order, numflux, labelBC, limiter, parameters, intparameters);
    return new FreeVol_BBMDM(*FreeVol_DualModel::DualN(dual, d), V, order, numflux, labelBC, limiter, parameters, intparameters);
}

static void Load_Init() {
    if (verbosity && !mpirank) cout << " load: FreeVol_bbmdm" << endl;
    FreeVol_RegisterModel("bbmdm", FreeVol_BBMDM_Create);
}
LOADFUNC(Load_Init)
