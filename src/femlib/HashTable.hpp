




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
  //size_t hash() const {return (size_t) v[0]  +  rotl(v[1],2) ;}
  // the smallest vertex only: the edges of a vertex are in one bucket (memory locality); when a vertex has many
  // edges, or the number of buckets shares a factor with 258, the chains are long and HashTable spreads the table
  // with HashKey2 (both vertices)
  size_t hash() const {return (size_t) v[0]  +  257LU*(size_t) v[0] ;}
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

// The second hash value of a key, used by HashTable after a spreading (see below): all the components of the key
// (the first hash value of the pairs uses the smallest vertex only)
template<class K> inline unsigned long long HashKey2(const K & k) { return (unsigned long long) k.hash(); }
template<class T> inline unsigned long long HashKey2(const SortArray<T,2> & k)
{ return ((unsigned long long) k.v[0] << 32) ^ (unsigned long long) k.v[1]; }
template<class T> inline unsigned long long HashKey2(const SortArray<T,3> & k)
{ return ((unsigned long long) k.v[0] << 42) ^ ((unsigned long long) k.v[1] << 21) ^ (unsigned long long) k.v[2]; }
template<class T> inline unsigned long long HashKey2(const SortArray<T,4> & k)
{ return ((unsigned long long) k.v[0] << 48) ^ ((unsigned long long) k.v[1] << 32) ^ ((unsigned long long) k.v[2] << 16)
         ^ (unsigned long long) k.v[3]; }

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
  // The bucket of a key is its hash value modulo nk (fast: the neighbouring keys of a structured numbering stay
  // close in memory). A numbering can defeat it (keys in a few buckets: a vertex with many edges, a number of
  // buckets sharing a factor with the hash, a numbering built against the hash). When the last searches compare
  // too many keys (more than 8 by search over a window of searches, checked when a key is not found: no cost for
  // the searches which find their key), the table is spread again with HashKey2 (all
  // the components of the key) mixed by a random odd multiplier (from the address of the table and a counter: a
  // numbering cannot be built against it in advance); the window doubles at each spreading, so the spreadings cost
  // O(n log n). The table is walked in insertion order and the chains keep the order of insertion, so this changes
  // no result, only the speed.
  unsigned long long mul;    // 0 (not spread), then a random odd multiplier
  size_t wfind0, wcol0, window;    // nfind and ncol at the start of the current window, length of the window
  size_t bucket(const K & key) const
  {
    if (__builtin_expect(mul == 0, 1)) return key.hash() % nk;    // the usual case: not spread
    unsigned long long x = HashKey2(key) * mul;
    return (size_t) ((x ^ (x >> 32)) % nk);
  }
  void spread()
  {
    static unsigned long long count = 0;
    unsigned long long z = (unsigned long long) (size_t) this + 0x9E3779B97F4A7C15ULL * (++count) + mul;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;    // splitmix64
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z ^= z >> 31;
    mul = z | 1ULL;
    window *= 2;    // the window doubles
    for (size_t j=0;j<nk;++j) head[j]=endhash;
    for (size_t i=0;i<n;++i)    // in the order of insertion: the chains keep the same order of equal keys
      {
        size_t k = bucket(t[i].k);
        t[i].next=head[k];
        head[k]=i;
      }
  }
  
  HashTable(size_t nnx,size_t nnk)
    :    n(0),nx(nnx),nk(nnk),ncol(0),nfind(0),
	 head(new size_t[nk]),t(new nKV[nx]),mul(0),wfind0(0),wcol0(0),window(1024)
  {  reset();}
  
  void reset() 
  {
    n=0;
    ncol=0;
    mul=0;
    wfind0=nfind;
    wcol0=ncol;
    window=1024;
    for (size_t j=0;j<nk;++j) 
      head[j]=endhash;
  }
  
  nKV *  find(const K & key)
  { 
    nfind++;
    for (size_t k=head[bucket(key)];k!=endhash;k=t[k].next)
      {
	++ncol;
	if(key == t[k].k) return t+k;
      }
    if (__builtin_expect(nfind - wfind0 >= window, 0))    // end of a window: long chains (> 8 comparisons by search)
      {
        if (ncol - wcol0 > 8*(nfind - wfind0)) spread();
        wfind0=nfind;
        wcol0=ncol;
      }
    return nullptr;
  } 
    // add FH  21 avril 2009
  size_t  operator()(nKV * p) { return p ? p-t : n;}
    
  iterator end(){ return t+n;}
  iterator begin(){ return t;}
    
  nKV *add(const K & key,const V & v)
  {
    size_t k =bucket(key);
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
