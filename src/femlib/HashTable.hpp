




inline size_t rotl(size_t value, int shift) {
    return (value << shift) | (value >> (sizeof(value) * 8 - shift));
}
template<typename T,int N>
struct SortArray {
};

template<typename T>
struct SortArray<T,1> {
  T v[1];

SortArray(T *a,int * sens=nullptr)
    {
        v[0]=a[0];
        if(sens) *sens =1;
    }
  SortArray(const T& a0)
  { 
    v[0]=a0;
  }
  SortArray(){}
  bool operator == (const SortArray<T,1> & t)  const
  {  return v[0] == t.v[0]  ;}
  bool operator<(const SortArray<T,1> & t)  const 
  {  return v[0] < t.v[0]  ;}  
  size_t hash() const {return (size_t) v[0];}
};


template<typename T>
struct SortArray<T,2> {
  //  using std::swap;
  T v[2];

    SortArray(T *a,int * sens=nullptr)
    { int s=1;
    v[0]=a[0];
    v[1]=a[1];
    if(v[0]>v[1]) s=-s,swap(v[0],v[1]);
    if(sens) *sens=s;
  }

  SortArray(const T& a0,const T &a1)
  { 
    v[0]=a0;
    v[1]=a1;
    if(v[0]>v[1]) swap(v[0],v[1]);
  }
  SortArray(){}
  bool operator == (const SortArray<T,2> & t)  const
  {  return v[0] == t.v[0] && v[1] == t.v[1] ;}
    bool operator<(const SortArray<T,2> & t)  const 
    {  return v[0] != t.v[0] ? v[0] < t.v[0] : v[1] < t.v[1] ;}  
  // both ends of the pair (v[0] + 257*v[0] used one end only); the number of buckets of HashTable is a prime number,
  // so that no common factor with 257 or with the numbering reduces the buckets reached; the table is walked in
  // insertion order, so the hash changes no result, only the speed
  size_t hash() const {return (size_t) v[0]  +  257LU*(size_t) v[1] ;}
};


template<typename T>
struct SortArray<T,3> {
  T v[3];
  SortArray(T *a,int *sens=nullptr)
  {
      int s=1;
    v[0]=a[0];
    v[1]=a[1];
    v[2]=a[2];
    if(v[0]>v[1]) s=-s,swap(v[0],v[1]);
    if(v[1]>v[2]) { 
      s=-s,swap(v[1],v[2]);
      if(v[0]>v[1]) s=-s,swap(v[0],v[1]);
    ASSERTION(v[0] <= v[1] && v[1] <= v[2] );
    }
   if(sens) *sens=s;
  }
  
  SortArray(){}
  bool operator == (const SortArray<T,3> & t)  const
  {  return v[0] == t.v[0] && v[1] == t.v[1]  && v[2] == t.v[2] ;}
    
  bool operator<(const SortArray<T,3> & t)  const 
    {  return v[0] != t.v[0] ? v[0] < t.v[0] :
           ( v[1] != t.v[1] ? v[1] < t.v[1] :  v[2] < t.v[2] );}  
 //size_t hash() const {return (size_t) v[0] + rotl(v[1],2) * rotl(v[2],4) ;}
    size_t hash() const {return (size_t) v[0]  +  257LU*(size_t) v[1] +   49993LU*(size_t) v[2] ;}

 // size_t hash() const {return (size_t) v[0];}
};

template<typename T>
struct SortArray<T,4> {
    T v[4];
    SortArray(T *a,int *sens=nullptr)
    {
        int s=1;
        v[0]=a[0];
        v[1]=a[1];
        v[2]=a[2];
        v[3]=a[3];
        if(v[0]>v[1]) s=-s,swap(v[0],v[1]);
        if(v[1]>v[2]) {
            s=-s,swap(v[1],v[2]);
            if(v[0]>v[1]) s=-s,swap(v[0],v[1]);
        }
        if(v[2]>v[3]) {
            s=-s,swap(v[3],v[2]);
            if(v[1]>v[2]) s=-s,swap(v[1],v[2]);
            if(v[0]>v[1]) s=-s,swap(v[0],v[1]);
        }

        ASSERTION(v[0] <= v[1] && v[1] <= v[2]  && v[2] <= v[3]);

        if(sens) *sens=s;
    }
    
    SortArray(){}
    bool operator == (const SortArray<T,4> & t)  const
    {  return v[0] == t.v[0] && v[1] == t.v[1]  && v[2] == t.v[2]  && v[3] == t.v[3] ;}
    
    bool operator<(const SortArray<T,4> & t)  const
    {  return v[0] != t.v[0] ? v[0] < t.v[0] :
        ( v[1] != t.v[1] ? v[1] < t.v[1] :
        ( v[2] !=  t.v[2] ? v[2] < t.v[2]: v[3] < t.v[3] ));}
 
//   size_t hash() const {return (size_t) v[0] + rotl(v[1],2) + rotl(v[2],4) + rotl(v[3],6);}
    size_t hash() const {return (size_t) v[0]  +  257LU*(size_t) v[1] +   66067LU*(size_t) v[2] +16974611LU*(size_t) v[3] ;}

  
};
template<typename T,int N>
ostream & operator<<(ostream & f,const SortArray<T,N> & item)
{ 
    for (int i=0;i<N;++i) f << " " << item.v[i];
    return f;
}

template<typename T,int N>
bool commonValue(const SortArray<T,N> & t) {
    for(int i=1;i<N;i++)
        if(t.v[i-1]==t.v[i])
            return true;
    return false;
}

// The number of buckets of a HashTable<K,V>: the number asked, except for the pairs (edges, SortArray<T,2>): the
// smallest prime number >= n which divides no sum of coefficients of the hash v0 + 257*v1. On a structured numbering
// the hash values of the edges are 258*v0 + c (or 257*v1 + c for the edges of one vertex), spread modulo a prime p
// only if p does not divide 258 or 257: with n buckets, square(515,515) reached 1032 of 266256 buckets. The other
// keys (faces, ...) keep the number asked (their hashes were not affected, and a prime number of buckets made the
// construction of small 3D meshes slower).
template<class K> struct HashTableBuckets { static size_t n(size_t nk) { return nk; } };
template<class T> struct HashTableBuckets< SortArray<T,2> > {
  static size_t n(size_t nk)
  {
    for (size_t p = nk < 5 ? 5 : (nk|1);; p+=2)
      {
        bool prime = (p != 43 && p != 257);    // 258 = 2*3*43
        for (size_t d=3; prime && d*d<=p; d+=2)
          if (p%d==0) prime=false;
        if (prime) return p;
      }
  }
};

template<class K,class V>
class HashTable {
public:
  struct   nKV { size_t next; K k; V v;
    nKV(){} };
  typedef nKV *iterator;
  size_t n,nx,nk,ncol,nfind;
  size_t * head;
  nKV * t;
  static const  size_t endhash= (size_t) -1; 
  
  HashTable(size_t nnx,size_t nnk)
    :    n(0),nx(nnx),nk(HashTableBuckets<K>::n(nnk)),ncol(0),nfind(0),
	 head(new size_t[nk]),t(new nKV[nx])
  {  reset();}
  
  void reset() 
  {
    n=0;
    ncol=0;
    for (size_t j=0;j<nk;++j) 
      head[j]=endhash;
  }
  
  nKV *  find(const K & key)
  { 
    nfind++;
    for (size_t k=head[key.hash() %nk];k!=endhash;k=t[k].next)
      {
	++ncol;
	if(key == t[k].k) return t+k;
      }
    return nullptr;
  } 
    // add FH  21 avril 2009
  size_t  operator()(nKV * p) { return p ? p-t : n;}
    
  iterator end(){ return t+n;}
  iterator begin(){ return t;}
    
  nKV *add(const K & key,const V & v)
  {
    size_t k =key.hash()%nk;
    assert(n<nx);
    t[n].v = v;
    t[n].k = key;
    t[n].next=head[k];
    head[k]=n;    
    return t+ n++;
  }    
  
  V & operator[](const K & key) 
  {
    nKV *p = find(key);
    if(p) return p->v;
    else return t[add(key,V())].v;
  }
  ~HashTable()
  {
    if(nfind && verbosity>4)
      cout << "    ~HashTable:   Cas moyen : " << (double) ncol/ nfind << endl;
    delete [] head;
    delete [] t;
  }

  //  pas de copie ....
private:
  HashTable(const HashTable&);
  void operator=(const HashTable&);
};
