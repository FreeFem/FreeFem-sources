#ifndef MeshPoint_hpp_
#define MeshPoint_hpp_
#include <climits>
//typedef double R;
#ifndef LONG_MIN
#if 1000000L*1000000L <0L
# define LONG_MIN -2147483647
#elif 1000000L*1000000L >0L
# define LONG_MIN -9223372036854775807
#endif
#endif
namespace  Fem2D {
const int notaregion=INT_MIN;
const long lnotaregion=INT_MIN;
const int notalabel=INT_MIN;
const double doublenotset = -123e100;

    
    
class MeshPointBase { public:
  
  R3 P;
  R3 PHat;
  union {
  const void * Th;    // any of the pointers of the union
  const Mesh2 * Th2;
  const Mesh3 * Th3;
  const MeshS * ThS;
  const MeshL * ThL;
  };
  union{
  const void * T;    // any of the pointers of the union
  const Triangle2 * T2;
  const Tet * T3;
  const TriangleS * TS;
  const EdgeL * TL;
      
  };
  long region, t,v,f,e,gsens; // triangle,vertex, face or edge
  long  label;
  R3 N; //  if on boundary
  bool outside;
  int VF;
  int d;
  int dHat;
  int meshuid; // the unique number of the mesh Th2 / Th3 / ThS / ThL (GenericMesh::uid), 0 if none
  R3 Nt; //  surface Normal/curve tangent
    





    void change(const R3 & PH,const Tet & tt,int ll)
    {
	T3= &tt;
	(R3 &) PHat = PH;
	(R3 &) P = (*T3)(PH);
	region = T3->lab;
	label = ll;
    t=(*Th3)(T3);
	v=f=e=-1;
	VF=0;
    d=3;// Bug correct v4
    dHat=3;
    Nt=R3();
    N=R3();

    }

   void unset()
   {
     P.x=doublenotset;
     P.y=doublenotset;
     P.z=doublenotset;
     T=nullptr;
     Th=nullptr;
     meshuid=0;
     label =notaregion;
     region = notaregion;
     VF=0;  
     d=0;
     dHat=0;
     Nt=R3();
     N=R3();
   }
   bool isUnset() const { return P.x == doublenotset;} // BofBof
   void set(R x=0.0,R y=0.0,R z=0.0)
   {
     P.x=x;
     P.y=y;
     P.z=z;
     T=nullptr;
     Th=nullptr;
     meshuid=0;
     label =0;
     region = notaregion;
     t=f=e=v=-1;
     VF=0;
     d=0;
     dHat=0;
     Nt=R3();
     N=R3();
   }



  // ------- 2D mesh
  void set(const R2 &P2,const R2 & P_Hat,const  baseFElement2 & K,int ll,const R2 &NN,int iedge)
   {
     P.x=P2.x; P.y=P2.y; P.z=0;
     PHat.x=P_Hat.x; PHat.y=P_Hat.y; PHat.z=0.;
     T2=&K.T;
     Th2=&K.Vh.Th;
     meshuid=Th2->uid;
     region = T2->lab;
     label = ll;
     v=f=-1;
     e=iedge;
     t=(*Th2)(T2);
     throwassert( Abs( (NN,NN) -1.0) < 1e-5 );
     N.x=NN.x; N.y=NN.y; N.z=0;
     Nt=R3(0.,0.,-1.);
     VF=0;
     d=2;
     dHat=2;
   }
  void set(const Mesh2 & aTh,const R2 &P2,const R2 & P_Hat,const  Triangle2 & aK,int ll,const R2 &NN,int iedge,int VFF=0)
   {
     P.x=P2.x; P.y=P2.y; P.z=0;
     PHat.x=P_Hat.x; PHat.y=P_Hat.y; PHat.z=0.;
     T2=&aK;
     Th2=&aTh;
     meshuid=Th2->uid;
     region = T2->lab;
     label = ll;
     v=f=-1;
     e=iedge;
     t=(*Th2)(T2);
     throwassert( Abs( (NN,NN) -1.0) < 1e-5 );
     N.x=NN.x; N.y=NN.y; N.z=0;
     Nt=R3(0.,0.,-1.);
     VF=VFF;
     d=2;
     dHat=2;
   }
  void set(const R2 &P2,const R2 & P_Hat,const  baseFElement2 & K,int ll)
   {
     P.x=P2.x; P.y=P2.y; P.z=0;
     PHat.x=P_Hat.x; PHat.y=P_Hat.y; PHat.z=0.;
     T2=&K.T;
     Th2=&K.Vh.Th;
     meshuid=Th2->uid;
     region = T2->lab;
     label = ll;
     t=(*Th2)(T2);
     v=f=e=-1;
     N=R3();
     Nt=R3(0.,0.,-1.);
     VF=0;
     d=2;
     dHat=2;
   }
  void set(const R2 &P2,const R2 & P_Hat,const  baseFElement2 & K)   // interpolation: label of the vertex or of the boundary edge
   {
     P.x=P2.x; P.y=P2.y; P.z=0;
     PHat.x=P_Hat.x; PHat.y=P_Hat.y; PHat.z=0.;
     T2=&K.T;
     Th2=&K.Vh.Th;
     meshuid=Th2->uid;
     region = T2->lab;
     v=f=e=-1;
     Nt=R3(0.,0.,-1.);
     N=R3();
     VF=0;
     t=(*Th2)(T2);
     int ll[3]={0,0,0},kk(0);
     if ( P_Hat.x<1.e-6) ll[kk++]=1;
     if ( P_Hat.y<1.e-6) ll[kk++]=2;
     if ( P_Hat.y+P_Hat.x>0.999999) ll[kk++]=0;
     if (kk==0) label=0;
     else if (kk==2)
      {
        v = 3-ll[0]-ll[1];// 3 = 0+1+2 opposite vertex
        label=(*T2)[v].lab;
      }
     else
      {
        e = ll[0];
        int ib = Th2->BoundaryEdgeOfElement(t,e);
        label= ib>=0 ? Th2->be(ib).lab : 0;
      }
     d=2;
     dHat=2;
   }
  void set(const  Mesh2 &aTh, const R2 &P2,const R2 & P_Hat,const  Triangle2 & aK,const int ll,bool coutside=false)
   {
     P.x=P2.x; P.y=P2.y; P.z=0;
     PHat.x=P_Hat.x; PHat.y=P_Hat.y; PHat.z=0.;
     T2=&aK;
     Th2=&aTh;
     meshuid=Th2->uid;
     region = T2->lab;
     label = ll;
     t= aTh(aK);
     v=f=e=-1;
     outside=coutside;
     VF=0;
     d=2;
     dHat=2;
     Nt=R3(0.,0.,-1.);
     N=R3();
   }
  void setP(const Mesh2 * pTh,int tt,int ss)
   {
     T2=&(*pTh)[tt];
     const Mesh2::Vertex & V=(*T2)[ss];
     P.x=V.x; P.y=V.y; P.z=0;
     PHat.x=R2::KHat[ss].x; PHat.y=R2::KHat[ss].y; PHat.z=0;
     Th2=pTh;
     meshuid=Th2->uid;
     region = T2->lab;
     label = V.lab;
     t=tt;
     f=e=-1;
     v=ss;
     VF=0;
     d=2;
     dHat=2;
     Nt=R3(0,0,1.);
     N=R3();
   }
  void change(const R2 & PH,const Triangle2 & tt,int ll)
   {
     T2= &tt;
     PHat.x=PH.x; PHat.y=PH.y; PHat.z=0;
     R2 PP=(*T2)(PH);
     P.x=PP.x; P.y=PP.y; P.z=0;
     region = T2->lab;
     label = ll;
     t=(*Th2)(T2);
     v=f=e=-1;
     VF=0;
     d=2;
     dHat=2;
     Nt=R3(0,0,1.);
     N=R3();
   }

  // ------- 3D volume
  void set(const R3 &P2,const R3 & P_Hat,const  baseFElement3 & K,int ll,const R3 &NN,int iface)
   {
     P=P2;
     PHat=P_Hat;
     T3=&K.T;
     Th3=&K.Vh.Th;
     meshuid=Th3->uid;
     region = T3->lab;
     label = ll;
     e=v=-1;
     f=iface;
     t=(*Th3)(T3);
     assert( Abs( (NN,NN) -1.0) < 1e-5 );
     N=NN;
     Nt=R3();
     VF=0;
     d=3;
     dHat=3;
   }
  void set(const Mesh3 & aTh,const R3 &P2,const R3 & P_Hat,const  Tet & aK,int ll,const R3 &NN,int iface,int VFF=0)
   {
     P=P2;
     PHat=P_Hat;
     T3=&aK;
     Th3=&aTh;
     meshuid=Th3->uid;
     region = T3->lab;
     label = ll;
     v=f=-1;
     t=(*Th3)(T3);
     v=e=-1;
     f=iface;
     assert( Abs( (NN,NN) -1.0) < 1e-5 );
     N=NN;
     Nt=R3();
     VF=VFF;
     d=3;
     dHat=3;
   }

  void set(const R3 &P2,const R3 & P_Hat,const  baseFElement3 & K,int ll)
   {
     P=P2;
     PHat=P_Hat;
     T3=&K.T;
     Th3=&K.Vh.Th;
     meshuid=Th3->uid;
     region = T3->lab;
     label = ll;
     t=(*Th3)(T3);
     v=f=e=-1;
     N=R3();
     Nt=R3();
     VF=0;
     d=3;
     dHat=3;
   }

     void set(const R3 &P2,const R3 & P_Hat,const  baseFElement3 & K)
   {
     P=P2;
     PHat=P_Hat;
     T3=&K.T;
     Th3=&K.Vh.Th;
     meshuid=Th3->uid;
     region = T3->lab;
     v=f=e=-1;
     N=R3();
     Nt=R3();
     VF=0;
     int ll[4],kk(0);
     if ( P_Hat.x<1.e-6) ll[kk++]=1;
     if ( P_Hat.y<1.e-6) ll[kk++]=2;
     if ( P_Hat.z<1.e-6) ll[kk++]=3;
     if ( P_Hat.x+P_Hat.y+P_Hat.z>0.999999) ll[kk++]=0;
     if (kk==0) label=0;
     else if (kk==3)
      {
	 v = 6-ll[0]-ll[1]-ll[2];// 3 = 0+1+2 sommet oppose
	 label=(*T3)[v].lab;
      }
     else  {
       //  on edge
       //ffassert(0); // a faire
       /*
       e = ll[0];
       int i1,i2,I3;

       Th3->VerticesNumberOfEdge(K.T,e,i1,i2);
       const BoundaryEdge * be=Th3->TheBoundaryEdge(i1,i2);
       label= be ? be->lab : 0;
       */
       label=-1;// to say
      }

     t=(*Th3)(T3);
     d=3;
     dHat=3;
   }

  void set(const  Mesh3 &aTh, const R3 &P2,const R3 & P_Hat,const  Tet & aK,const int ll,bool coutside=false)
   {
     P=P2;
     PHat=P_Hat;
     T3=&aK;
     Th3=&aTh;
     meshuid=Th3->uid;
     region = T3->lab;
     label = ll;
     t=(*Th3)(T3);
     v=f=e=-1;
     N=R3();
     Nt=R3();
    // area=mes;
     outside=coutside;
     VF=0;
     d=3;
     dHat=3;
   }

  void setP(const Mesh3 * pTh,int tt,int ss)
   {
     T3=&(*pTh)[tt];
     const Mesh3::Vertex & V=(*T3)[ss];
     P= V ;
     PHat = TetHat[ss];
     Th3=pTh;
     meshuid=Th3->uid;
     region = T3->lab;
     label = V.lab;
     t=tt;
     v=f=e=-1;
     v=ss;
     VF=0;
     d=3;
     dHat=3;
     N=R3();
     Nt=R3();
   }

// --------3D surface
    void set(const R3 &P2,const R2 & P_Hat,const  baseFElementS & K,int ll,const R3 &NN,int iedge )
    {
        P=P2;
        PHat.x=P_Hat.x;
        PHat.y=P_Hat.y;
        PHat.z=0;
        TS=&K.T;
        //const MeshS &ThIS  = *ThI.meshS;
        ThS=&K.Vh.Th;
        meshuid=ThS->uid;
        region = TS->lab;
        label = ll;
        v=f=-1;
        e=iedge;
        t=(*ThS)(TS);
        throwassert( Abs( (NN,NN) -1.0) < 1e-5 );
        N=NN;
        Nt=TS->NormalTUnitaire();
        VF=0;
        d=3;
        dHat=2;
    }
    void set(const R3 &P2,const R2 & P_Hat,const  baseFElementS & K,int ll,const R3 &NN,const R3 &NNt,int iedge )
    {
        P=P2;
        PHat.x=P_Hat.x;
        PHat.y=P_Hat.y;
        PHat.z=0;
        TS=&K.T;
        //const MeshS &ThIS  = *ThI.meshS;
        ThS=&K.Vh.Th;
        meshuid=ThS->uid;
        region = TS->lab;
        label = ll;
        v=f=-1;
        e=iedge;
        t=(*ThS)(TS);
        throwassert( Abs( (NN,NN) -1.0) < 1e-5 );
        N=NN;
        throwassert( Abs( (NNt,NNt) -1.0) < 1e-5 );
        Nt=NNt;
        
        VF=0;
        d=3;
        dHat=2;
    }
    void set(const MeshS & aTh,const R3 &P2,const R2 & P_Hat,const TriangleS & aK,int ll,const R3 &NN,const R3 &NNt,int iedge,int VFF=0 )
    {
        P=P2;
        PHat.x=P_Hat.x;
        PHat.y=P_Hat.y;
        PHat.z=0;
        TS=&aK;
        ThS=&aTh;
        meshuid=ThS->uid;
        region = TS->lab;
        label = ll;
        v=f=-1;
        t=(*ThS)(TS);
        e=iedge;
        throwassert( Abs( (NN,NN) -1.0) < 1e-5 );
        N=NN;
        throwassert( Abs( (NNt,NNt) -1.0) < 1e-5 );
        Nt=NNt;
        VF=VFF;
        d=3;
        dHat=2;
    }
    void set(const MeshS & aTh,const R3 &P2,const R2 & P_Hat,const TriangleS & aK,int ll,const R3 &EE,int iedge,int VFF=0 )
    {
        P=P2;
        PHat.x=P_Hat.x;
        PHat.y=P_Hat.y;
        PHat.z=0;
        TS=&aK;
        ThS=&aTh;
        meshuid=ThS->uid;
        region = TS->lab;
        label = ll;
        v=f=-1;
        t=(*ThS)(TS);
        e=iedge;
      //  throwassert( Abs( (NN,NN) -1.0) < 1e-5 );
        Nt = TS->NormalTUnitaire();//
        R3 NN = Nt^EE;
        R lN =(NN,NN);
        N=NN/lN;
        
        VF=VFF;
        d=3;
        dHat=2;
    }
    void set(const R3 &P2, const R2 & P_Hat,const baseFElementS & K,int ll)
    {
        P=P2;
        PHat=P_Hat;
        PHat.y=P_Hat.y;
        PHat.z=0;
        TS=&K.T;
        ThS=&K.Vh.Th;
        meshuid=ThS->uid;
        region = TS->lab;
        label = ll;
        t=(*ThS)(TS);
        v=f=e=-1;
        N=R3();
        Nt = TS->NormalTUnitaire();
        VF=0;
        d=3;
        dHat=2;
    }

    void set(const R3 &P2, const R2 & P_Hat,const  baseFElementS & K)
    {
        P=P2;
        PHat=P_Hat;
        PHat.x=P_Hat.x;
        PHat.y=P_Hat.y;
        PHat.z=0;
        TS=&K.T;
        ThS=&K.Vh.Th;
        meshuid=ThS->uid;
        region = TS->lab;
        v=f=e=-1;
        N=R3();
        Nt= TS->NormalTUnitaire();
        VF=0;
        int ll[3],kk(0);
        if ( P_Hat.x<1.e-6) ll[kk++]=1;
        if ( P_Hat.y<1.e-6) ll[kk++]=2;
        if ( P_Hat.y+P_Hat.x>0.999999) ll[kk++]=0;
        if (kk==0) label=0;
        else if (kk==2) {
          v = 3-ll[0]-ll[1];// 3 = 0+1+2 sommet oppose
          label=(*TS)[v].lab;
        }
        else  {
          //  e = ll[0];
           // int i1,i2;
           // Th->VerticesNumberOfEdge(K.T,e,i1,i2);
           // const BoundaryEdge * be=Th->TheBoundaryEdge(i1,i2);
           // label= be ? be->lab : 0;
            // R2 E(K.T.Edge(ke));
            // (R2 &) N = E.perp()/Norme2(E);

            label=-1;// to say

            //cout << "lab =" <<  label << " " << e << " " <<  kk << " " << P_Hat
            //    << ": " <<  K.number << " , " << (R2) P << " " << N << endl;
        }

        t=(*ThS)(TS);
        d=3;
        dHat=2;
    }

    void set(const  MeshS &aTh, const R3 &P2,const R3 & P_Hat,const TriangleS & aK,const int ll,bool coutside=false)
    {
        P=P2;
        PHat=P_Hat;
        TS=&aK;
        ThS=&aTh;
        meshuid=ThS->uid;
        region = TS->lab;
        label = ll;
        t=(*ThS)(TS);
        v=f=e=-1;
        N=R3();
        Nt= TS->NormalTUnitaire();
        outside=coutside;
        VF=0;
        d=3;
        dHat=2;
    }

    void set(const  MeshS &aTh, const R3 &P2,const R3 & P_Hat,const TriangleS & aK,const R3 &NNt,const int ll, bool coutside=false)
    {
        P=P2;
        PHat=P_Hat;
        TS=&aK;
        ThS=&aTh;
        meshuid=ThS->uid;
        region = TS->lab;
        label = ll;
        t=(*ThS)(TS);
        v=f=e=-1;
        N=R3();
        throwassert( Abs( (NNt,NNt) -1.0) < 1e-5 );
        Nt.x=NNt.x;
        Nt.y=NNt.y;
        Nt.z=NNt.z;
        outside=coutside;
        VF=0;
        d=3;
        dHat=2;
    }
    
    
    
    void setP(const MeshS * pTh,int tt,int ss)
    {
        TS=&(*pTh)[tt];
        const Mesh3::Vertex & V=(*TS)[ss];
        P= V ;
        PHat = TriangleHat[ss];
        ThS=pTh;
        meshuid=ThS->uid;
        region = TS->lab;
        label = V.lab;
        t=tt;
        v=f=e=-1;
        v=ss;
        VF=0;
        N=R3();
        Nt= TS->NormalTUnitaire();
        d=3;
        dHat=2;
    }


  // --------
    
    
 // --------3D line
 void set(const R3 &P2,const R1 & P_Hat,const baseFElementL & K,int ll,const R3 &NN,int ipoint)
 {
        P=P2;
        PHat=P_Hat;
        TL=&K.T;
        ThL=&K.Vh.Th;
        meshuid=ThL->uid;
        region = TL->lab;
        label = ll;
        v=f=e=-1;
        v=ipoint;
        t=(*ThL)(TL);
        throwassert( Abs( (NN,NN) -1.0) < 1e-5 );
        N=NN;
        Nt = TL->TangenteUnitaire();
        VF=0;
        d=3;
        dHat=1;
    }

void set(const R3 &P2,const R1 & P_Hat,const baseFElementL & K,int ll,const R3 &NN,const R3 &NNt,int ipoint)
{
       P=P2;
       PHat=P_Hat;
       TL=&K.T;
       ThL=&K.Vh.Th;
       meshuid=ThL->uid;
       region = TL->lab;
       label = ll;
       v=f=e=-1;
       v=ipoint;// Correction F.H Juin 2021
       t=(*ThL)(TL);
       throwassert( ipoint <0 ||  Abs( (NN,NN) -1.0) < 1e-5 );
       N=NN;
       throwassert( Abs( (NNt,NNt) -1.0) < 1e-5 );
       Nt=NNt;
       VF=0;
       d=3;
       dHat=1;
   }
  
   void set(const MeshL & aTh,const R3 &P2,const R1 & P_Hat,const EdgeL & aK,int ll,const R3 &NN,int ipoint,int VFF=0)
   {
        P=P2;
        PHat=P_Hat;
        TL=&aK;
        ThL=&aTh;
        meshuid=ThL->uid;
        region = TS->lab;
        label = ll;
        v=f=e=-1;
        t=(*ThL)(TL);
        v=ipoint;// correction FH juin 2021
        throwassert( Abs( (NN,NN) -1.0) < 1e-5 );
        N=NN;
        Nt = TL->TangenteUnitaire();
        VF=VFF;
        d=3;
        dHat=1;
    }
    
    void set(const MeshL & aTh,const R3 &P2,const R1 & P_Hat,const EdgeL & aK,int ll,const R3 &NN,const R3 &NNt,int ipoint,int VFF=0)
    {
        P=P2;
        PHat=P_Hat;
        TL=&aK;
        ThL=&aTh;
        meshuid=ThL->uid;
        region = TS->lab;
        label = ll;
        v=f=e=-1;
        t=(*ThL)(TL);
        v=ipoint;// correction FH juin 2021
        throwassert( ipoint <0 || Abs( (NN,NN) -1.0) < 1e-5 );
        N=NN;
        throwassert( Abs( (NNt,NNt) -1.0) < 1e-5 );
        Nt=NNt;
        VF=VFF;
        d=3;
        dHat=1;
    }
    
    void set(const R3 &P2, const R1 & P_Hat,const baseFElementL & K,int ll)
    {
        P=P2;
        PHat=P_Hat;
        TL=&K.T;
        ThL=&K.Vh.Th;
        meshuid=ThL->uid;
        region = TL->lab;
        label = ll;
        t=(*ThL)(TL);
        v=f=e=-1;
        N=R3();
        Nt = TL->NormalTUnitaire();
        VF=0;
        d=3;
        dHat=1;
    }
    
    void set(const R3 &P2, const R1 & P_Hat,const  baseFElementL & K)
    {
        P=P2;
        PHat=P_Hat;
        TL=&K.T;
        ThL=&K.Vh.Th;
        meshuid=ThL->uid;
        region = TL->lab;
        v=f=e=-1;
        N=R3();
        Nt = TL->TangenteUnitaire();
        VF=0;
        if ( P_Hat.x<1.e-6) label=0;
        else
            label=-1;// to say
       
        t=(*ThL)(TL);
        d=3;
        dHat=1;
    }
    
    void set(const  MeshL &aTh, const R3 &P2,const R1 & P_Hat,const EdgeL & aK,const int ll,bool coutside=false)
    {
        P=P2;
        PHat=P_Hat;
        TL=&aK;
        ThL=&aTh;
        meshuid=ThL->uid;
        region = TL->lab;
        label = ll;
        t=(*ThL)(TL);
        v=f=e=-1;
        N=R3();
        Nt = TL->TangenteUnitaire();
        outside=coutside;
        VF=0;
        d=3;
        dHat=1;
    }
    
    void set(const  MeshL &aTh, const R3 &P2,const R1 & P_Hat,const EdgeL & aK,const R3 &NNt,const int ll,bool coutside=false)
     {
         P=P2;
         PHat=P_Hat;
         TL=&aK;
         ThL=&aTh;
         meshuid=ThL->uid;
         region = TL->lab;
         label = ll;
         t=(*ThL)(TL);
         v=f=e=-1;
         N=R3();
         throwassert( Abs( (NNt,NNt) -1.0) < 1e-5 );
         Nt=NNt;
         outside=coutside;
         VF=0;
         d=3;
         dHat=1;
     }
    
    void setP(const MeshL * pTh,int tt,int ss)
    {
        TL=&(*pTh)[tt];
        const MeshL::Vertex & V=(*TL)[ss];
        P= V ;
        PHat = PointHat[ss];
        ThL=pTh;
        meshuid=ThL->uid;
        region = TL->lab;
        label = V.lab;
        t=tt;
        v=f=e=-1;
        v=ss;
        VF=0;
        N=R3();
        Nt = TL->TangenteUnitaire();
        d=3;
        dHat=1;
    }
    
    
    // --------

};
class MeshPoint : public MeshPointBase { public:
  MeshPointBase other;
  // 2D mesh (Mesh2)
  void set(const R2 &P2,const R2 & P_Hat,const  baseFElement2 & K,int ll,const R2 &NN,int iedge) {
     MeshPointBase::set(P2,P_Hat,K,ll,NN,iedge); }
  void set(const Mesh2 & aTh,const R2 &P2,const R2 & P_Hat,const  Triangle2 & aK,int ll,const R2 &NN,int iedge,int VFF=0) {
     MeshPointBase::set(aTh,P2,P_Hat,aK,ll,NN,iedge,VFF); }
  void set(const R2 &P2,const R2 & P_Hat,const  baseFElement2 & K,int ll) {
     MeshPointBase::set(P2,P_Hat,K,ll); }
  void set(const R2 &P2,const R2 & P_Hat,const  baseFElement2 & K) {
     MeshPointBase::set(P2,P_Hat,K); }
  void set(const  Mesh2 &aTh, const R2 &P2,const R2 & P_Hat,const  Triangle2 & aK,const int ll,bool coutside=false) {
     MeshPointBase::set(aTh,P2,P_Hat,aK,ll,coutside); }
  void setP(const Mesh2 * pTh,int tt,int ss) {
     MeshPointBase::setP(pTh,tt,ss); }
  void change(const R2 & PH,const Triangle2 & tt,int ll) {
     MeshPointBase::change(PH,tt,ll); }
  void unset() {  MeshPointBase::unset(); }

  // 3D volume
  void set(const R3 &P2,const R3 & P_Hat,const  baseFElement3 & K,int ll,const R3 &NN,int iedge) {
     MeshPointBase::set(P2,P_Hat,K,ll,NN,iedge);
     }
  void set(const Mesh3 & aTh,const R3 &P2,const R3 & P_Hat,const  Tet & aK,int ll,const R3 &NN,int iedge) {
    MeshPointBase::set(aTh,P2,P_Hat,aK,ll,NN,iedge);
    }
  void set(const Mesh3 & aTh,const R3 &P2,const R3 & P_Hat,const  Tet & aK,int ll,const R3 &NN,int iedge,int VFF) {
    MeshPointBase::set(aTh,P2,P_Hat,aK,ll,NN,iedge,VFF);
    }
  void set(const R3 &P2,const R3 & P_Hat,const  baseFElement3 & K) {
     MeshPointBase::set(P2,P_Hat,K);
     
    }
  void set(const  Mesh3 &aTh, const R3 &P2,const R3 & P_Hat,const  Tet & aK,
           const int ll,bool coutside=false) {
    MeshPointBase::set(aTh,P2,P_Hat,aK,ll,coutside);
    
  }

  // 3D surface
  void set(const R3 &P2,const R2 & P_Hat,const  baseFElementS & K,int ll,const R3 &NN,int iedge) {
      MeshPointBase::set(P2,P_Hat,K,ll,NN,iedge);
    }
  void set(const R3 &P2,const R2 & P_Hat,const  baseFElementS & K,int ll,const R3 &NN,const R3 &NNt,int iedge) {
      MeshPointBase::set(P2,P_Hat,K,ll,NN,NNt,iedge);
      }
  void set(const MeshS & aTh,const R3 &P2,const R2 & P_Hat,const TriangleS &aK,int ll,const R3 &EE,int iedge) {
      MeshPointBase::set(aTh,P2,P_Hat,aK,ll,EE,iedge);
      }
    
  
  void set(const MeshS & aTh,const R3 &P2,const R2 & P_Hat,const TriangleS &aK,int ll,const R3 &NN,const R3 &NNt,int iedge,int VFF=0) {
      MeshPointBase::set(aTh,P2,P_Hat,aK,ll,NN,NNt,iedge,VFF);
      }
    
  void set(const R3 &P2,const R2 & P_Hat,const  baseFElementS & K) {
      MeshPointBase::set(P2,P_Hat,K);
    
  }
  void set(const MeshS &aTh, const R3 &P2,const R2 & P_Hat,const TriangleS &aK, const int ll,bool coutside=false) {
      MeshPointBase::set(aTh,P2,P_Hat,aK,ll,coutside);
      
    }
  void set(const MeshS &aTh, const R3 &P2,const R2 & P_Hat,const TriangleS &aK,const R3 &NNt, const int ll,bool coutside=false) {
      MeshPointBase::set(aTh,P2,P_Hat,aK,NNt,ll,coutside);
      
  }
    
  // 3D curve
  void set(const R3 &P2,const R1 & P_Hat,const  baseFElementL & K,int ll,const R3 &NN,int ipoint) {
      MeshPointBase::set(P2,P_Hat,K,ll,NN,ipoint);
      }
  void set(const R3 &P2,const R1 & P_Hat,const  baseFElementL & K,int ll,const R3 &NN,const R3 &NNt,int ipoint) {
      MeshPointBase::set(P2,P_Hat,K,ll,NN,NNt,ipoint);
      }
  void set(const MeshL & aTh,const R3 &P2,const R1 & P_Hat,const EdgeL &aK,int ll,const R3 &NN,int ipoint) {
      MeshPointBase::set(aTh,P2,P_Hat,aK,ll,NN,ipoint);
      }
 // void set(const MeshL & aTh,const R3 &P2,const R1 & P_Hat,const EdgeL &aK,int ll,const R3 &NN,const R3 &NNt,int ipoint,int VFF) {
 //     MeshPointBase::set(aTh,P2,P_Hat,aK,ll,NN,NNt,ipoint,VFF);
 //     }
  void set(const R3 &P2,const R1 & P_Hat,const  baseFElementL & K) {
      MeshPointBase::set(P2,P_Hat,K);
      
   }
  void set(const MeshL &aTh, const R3 &P2,const R1 & P_Hat,const EdgeL &aK, const int ll,bool coutside=false) {
      MeshPointBase::set(aTh,P2,P_Hat,aK,ll,coutside);
   }
  void set(const MeshL &aTh, const R3 &P2,const R1 & P_Hat,const EdgeL &aK,const R3 &NNt, const int ll,bool coutside=false) {
      MeshPointBase::set(aTh,P2,P_Hat,aK,NNt,ll,coutside);
  }
//fin 3d
 
    
  void set(R x=0.0,R y=0.0,R z=0.0) {
     MeshPointBase::set(x,y,z);
     }
    void change(const R3 & PH,const Tet & tt,int ll) {
	MeshPointBase::change(PH,tt,ll);
     }
  void setP(const Mesh3 * pTh,int tt,int ss) {  // 3D volume
      MeshPointBase::setP(pTh,tt,ss);
       }
  void setP(const MeshS * pTh,int tt,int ss) {  // 3D surface
      MeshPointBase::setP(pTh,tt,ss);
       }
  void setP(const MeshL * pTh,int tt,int ss) {  // 3D line
      MeshPointBase::setP(pTh,tt,ss);
       }

   bool operator==(const MeshPoint & mp) const {
      return T == mp.T &&  P.x == mp.P.x && P.y == mp.P.y
          && P.z == mp.P.z ;}
  bool  SetAdj() {// for jump, mean , etc ...
      if (d==2 && T2) {    // 2D mesh
          if (!(Th2 && t >=0 && e>=0)) return false;
          if(VF==0)
          {
              static const int nve[3][2] = {{1,2},{2,0},{0,1}};    // vertices of the edges of a triangle
              int ieo=e,to=t,ie=e;
              int ta=Th2->ElementAdj(t,ie);
              if ( ta < 0 || ta == to ) return false;    // boundary edge
              t=ta;
              e=ie;
              int io0=nve[ieo][0];
              int i0=nve[e][0];
              int i1=nve[e][1];
              T2= &(*Th2)[t];
              region = T2->lab;
              R l[3];
              l[1]=PHat.x;
              l[2]=PHat.y;
              l[0]=1-PHat.x-PHat.y;
              R le=l[io0];
              l[i1]=le;
              l[i0]=1-le;
              l[3-i1-i0]=0;
              PHat.x=l[1];
              PHat.y=l[2];
              gsens = -gsens;
          }
          else
              ffassert(0);
          return true;
      }
      if (d==3)
      { //  long region, t,v,f,e,gsens; // triangle,vertex, face or edge

          if( dHat==1)
              if(VF==0)
              {
                  int ieo=v,to=t,ie=v;
                  t=ThL->ElementAdj(t,ie);
                  if ( t == to ||  t <  0 ) { t=to; return false;}
                  v=ie;
                  TL = &(*ThL)[t];
                  region = TL->lab;
                  PHat.x = v; //  absisse is   local number of vertex. FH 2023
                  gsens = -gsens;
                  if(verbosity > 999)
                   cout << " SetAdj L"<<  to << " -> " << t << " P "<< P << " " << ieo<< " ->  " << v << endl;
              }
              else
              { //
                  VF = 1 + VF%2;
                  ffassert(0); // a faire
              }          else if( dHat==2)
          {
              if (!(ThS && TS && t >=0 && e>=0)) return false;//  modif
              if(VF==0)
              {
                  int ieo=e,to=t,ie=e;
                  
                  t=ThS->ElementAdj(t,ie);
   
                  if ( t == to ||  t <  0 ) { t=to; return false;}
                  e=ie;
                  TS = &(*ThS)[t];
                  int io0=VerticesOfTriangularEdge[ieo][0];
                  //     int io1=VerticesOfTriangularEdge[ieo][1];
                  int i0=VerticesOfTriangularEdge[e][0];
                  int i1=VerticesOfTriangularEdge[e][1];
                  region = TS->lab;
                  R l[3];
                  l[1]=PHat.x;
                  l[2]=PHat.y;
                  l[0]=1-PHat.x-PHat.y;
                  R le=l[io0];
                  l[i1]=le;
                  l[i0]=1-le;
                  l[3-i1-i0]=0;
                  PHat.x=l[1];
                  PHat.y=l[2];
                  gsens = -gsens;
                  if(verbosity > 999)
                   cout << " SetAdj S"<<  to << " -> " << t << " P "<< P << endl;
              }
              else
              { //
                  VF = 1 + VF%2;
                  ffassert(0); // a faire
              }
             
          }
          else if( dHat==3)
          {
              if (!(Th3 && T3 && t >=0 && f>=0)) return false;//  modif
              if(VF==0)
              {
                  int ieo=f,to=t,ie=f;
                  
                  t=Th3->ElementAdj(t,ie);
   
                  if ( t == to ||  t <  0 ) { t=to; return false;}
                  f=ie;
                  T3 = &(*Th3)[t];
                  double l[4];
                  const Tet & K = *T3;
                  R3 Po =P;
                  R detK = 6.*K.mesure() ;
                  l[1]=det(K[0],P,K[2],K[3])/detK;
                  l[2]=det(K[0],K[1],P,K[3])/detK;
                  l[3]=det(K[0],K[1],K[2],P)/detK;
                  l[0]=1-l[1]-l[2]-l[3];
                  PHat= R3(l+1);
                  region = T3->lab;
                  gsens = -gsens;
                  if(verbosity > 999)
                  cout << " SetAdj 3"<<  to << " -> " << t << " P "<< P << endl;
              }
              else
              { //
                  VF = 1 + VF%2;
                  ffassert(0); // a faire
              }
             
          }
          else
          {
              ffassert(0); // bug !!!!
          }

      }
      else ffassert(0); // Bof Bof
     return true;
   }
  };

ostream & operator << ( ostream &,const  MeshPoint & )  ;
inline static MeshPoint* MeshPointStack(Stack s) {void * p= static_cast<void **>(s)[MeshPointStackOffset];throwassert(p); return static_cast<MeshPoint*>( p);}
inline static void MeshPointStack(Stack s,MeshPoint* mp) {*static_cast<MeshPoint**>(static_cast<void *>(s)) = mp;}
#ifdef NEWFFSTACK
inline static MeshPoint* MeshPointStack(void * s) {void * p= static_cast<void **>(s)[MeshPointStackOffset];throwassert(p); return static_cast<MeshPoint*>( p);}
inline static void MeshPointStack( void *s,MeshPoint* mp) {*static_cast<MeshPoint**>(static_cast<void *>(s)) = mp;}

#endif

}
#endif
