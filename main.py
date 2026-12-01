import json,math,os
Q=lambda a,p=.5:sorted(a)[int(p*(len(a)-1))]
D=lambda a:max(.03,Q([abs(y-x) for x,y in zip(a,a[1:])] or [0]))
def S(a):
	m=Q(a)
	d=D(a)
	z=[x-m for x in a]
	c=max(0,min(.8,sum(x*y for x,y in zip(z,z[1:]))/(sum(x*x for x in z)+1e-9)))
	return m,Q(a,.9),d,max(1.5*Q([*map(abs,z)]),d),math.sqrt((1+c)/(1-c))
def solve(T,y):
	n=len(T)
	Y=[*map(math.log,y)]
	s=sorted(Y)
	h=-9e9
	g=.35
	for k in range(1,n-3):
		if s[k]-s[k-1]>g:
			t=(s[k-1]+s[k])/2
			a=[x>t for x in Y]
			z=[*zip(a,a[1:])]
			r=sum(x^y for x,y in z)
			if s[(n+k)//2]-s[k//2]>=(2.2 if k>.5*n or r<3 and not a[0] else 1.2) and any(x&y for x,y in z):
				g,h=s[k]-s[k-1],t
	A=[i for i in range(n) if Y[i]>h]
	n=len(A)
	if n<15 or T[A[-1]]-T[A[0]]<14:return"insufficient_data",None
	T=[T[i] for i in A]
	Y=[Y[i] for i in A]
	R=lambda k,d=max(3.5,4*D(T)):k and(A[k]>A[k-1]+1 or T[k]-T[k-1]>=d)
	g=max(5*D(Y),.5)
	C=[i for i in range(n) if min(abs(Y[i]-x) for x in Y[max(0,i-1):i]+Y[i+1:i+2])<=g]
	if len(C)<6:return"insufficient_data",None
	b={}
	for i in C:b.setdefault(int(T[i]-T[0]),[]).append(i)
	X,L,K=zip(*[(Q([T[i] for i in g]),Q([Y[i] for i in g]),g[0]) for g in b.values()])
	M=len(X)
	P=[0]
	W=[0]
	for y in L:
		P.append(P[-1]+y)
		W.append(W[-1]+y*y)
	u=lambda a,b:(P[b]-P[a])/(b-a)
	v=lambda a,b:W[b]-W[a]-(P[b]-P[a])*u(a,b)
	E=[i for i in range(1,M) for k in[K[i]] if 6<=k<=n-7 and T[k-1]-T[0]>=9 and T[-1]-T[k]>=13]
	if E:
		O=lambda i:(T[K[i]-1]+T[K[i]])/2 if A[K[i]]>A[K[i]-1]+1 else T[K[i]]
		l,h=E[0],E[-1]+1
		def H(f,e=M):
			r=min(h,e-3)
			if l>=r:return 9e9,1
			k=max(1,e//500)
			t,y=X[:e:k],L[:e:k]
			m=len(y)
			p,b=r,l
			for w in(max(1,(r-l)//25),5,1):
				s=9e9
				for j in range(max(l,b-p),min(r,b+p+1),w):
					u=[max(0,x-X[j])**f for x in t]
					a=sum(u)/m
					q=sum((x-a)**2 for x in u)
					d=sum((x-a)*y for x,y in zip(u,y))
					q=v(0,e)-d*d/q*e/m if q>1e-9 and d>0 else 9e9
					if q<s:s,b=q,j
				p=w
			return s,b
		g=min(((v(0,i)+v(i,M),i) for i in E if u(i,M)>u(0,i)),default=0)
		p=max(E,key=lambda i:L[i]+L[i+(i<M-1)])
		f=min(((v(0,a)+v(a,b)+v(b,M),a,b) for a in range(max(l,p-25),p+1) for b in range(p+1,min(M-1,p+25)) if K[b]-K[a]>2 and u(a,b)>max(u(0,a),u(b,M))+.15),default=0)
		o=w=0
		if f:
			s,a,b=f
			m,q,_,p,_=S(L[:a])
			e=Q(L[a:b],.75)-m
			t=[T[i] for i in C if K[a]<=i<K[b] and Y[i]>m+.35*e]
			if len(t)>2 and t[-1]-t[0]>=1.5 and not(R(K[a]) and X[b-1]-X[a]<=4 and L[a]>L[b-1]+.35*e) and Q(L[b:],.9)<m+.5*e and e>=max(.2,3*p,q-m+1.5*p):
				o=s,a
		if g:
			s,j=min(g,H(1))
			a,b=L[:j],L[j:]
			r=[y for x,y in zip(X[j:],b) if x<=T[C[-1]]-6]
			m,q,d,p,c=S(a)
			x,e=Q(b),Q(b[2*len(b)//3:])
			k=p>2*d and min(Q(b,.2)-Q(a,.2),Q(b,.8)-q)>=max(.2,2.5*d)
			z=max(.15,2.5*d if k else max(2*p,5*p*c/math.sqrt(min(j,M-j))))
			if max(x,e)-m>=z and Q(r or b,.8)-m>=.75*z and(k or e>q+max(.1,1.5*d)):
				w=s+1e-9
		if o and(not w or o[0]<.8*w):return"spike_recovery",O(o[1])
		if w:
			a=X[j:]
			r=[y for x,y in zip(a,b) if x>=(a[0]+a[-1])/2]
			if len(r)>1 and Q(r[len(r)//2:])-Q(r[:len(r)//2])>=max(.08*(e-m),1.2*D(b),.05):
				_,j,f=min((c*s,i,f) for f,c in((1,1),(.5,1.05),(.75,1.05),(2,1.25)) for s,i in[H(f)])
				if f>=1:
					q=Q(L[:j])
					c=max(next((k for k in range(j,M) if L[k]>=q+.35*(e-q)),M),j+12)
					if c<M-3 and(f<2 or H(1,c)[0]<1.03*H(2,c)[0]):j=max(j,H(1,c)[1])
				return"sustained_rise",O(j)
			j=g[1]
			while j>l and m+max(.1,2*d)<L[j-1]<x-.1*(x-m):j-=1
			return"step_stable",O(j)
	r=[y for x,y in zip(X,L) if x<T[C[-5]]]
	if len(r)>3:
		m,q,_,p,_=S(r)
		t=max(m+3*p,m+.2,q+1.5*p)
		k=next((k for k in range(len(C)) if Y[C[~k]]<=t),9)
		if 2<=k<=5:
			a=C[-k]
			if T[-1]-(T[a-1]+T[a])/2<7 and not(R(a) and Y[a]==max(Y[i] for i in C[-k:]) and Y[C[-1]]<m+.75*(Y[a]-m)):
				return"insufficient_data",None
	return"no_change",None
a,b=os.environ.get("MAKEFUN_INPUT_DIR","/input"),os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
os.makedirs(b,exist_ok=True)
for f in sorted(os.listdir(a)):
	if f.endswith(".in"):
		with open(f"{a}/{f}",encoding="utf-8") as fh:d=json.load(fh)
		with open(f"{b}/{f[:-3]}.out","w",encoding="utf-8") as oh:json.dump(dict(zip(("label","onset_time"),solve(d["timestamps"],d["values"]))),oh)
