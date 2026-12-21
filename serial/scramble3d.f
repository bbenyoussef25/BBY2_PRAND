c
c     We randomly order the rows, columns, and (x,y) surfaces of the
c     3D cellular array.
c
      subroutine scramble3d(pt_mark,rowmat,colmat,xymat,npx,npy,npz)
c
      implicit none
c
      integer*4 i,j,k
      integer*4 nrow,ncol,nxy
      integer*4 npx,npy,npz,npxpro,npypro,npzpro
      integer*4 pt_mark(npx+npy+npz),rowmat(npy),colmat(npx),xymat(npz)
      integer*8 iseed
      real*8    pre,randmlc
c
      common /list13/ iseed
c
c     Rows 1 to npy are ordered sequentially, then saved in pt_mark(1:npy)
c     before their order is randomized.
c
      do 40 i=1,npy
         pt_mark(i)=i
 40   continue
c
      npypro=npy
      do 45 i=1,npy
         pre=randmlc(iseed)*npypro+1.0
         j=int(pre)
         nrow=pt_mark(j)
         do 50 k=j,npypro-1
            pt_mark(k)=pt_mark(k+1)
 50      continue
         pt_mark(npypro)=0
         npypro=npypro-1
         rowmat(i)=nrow
 45   continue
c
c     Columns 1 to npx are ordered sequentially, then saved in 
c     pt_mark(1:npx). Next, they are ordered randomly.
c
      do 55 i=1,npx
        pt_mark(i)=i
 55   continue
c
      npxpro=npx
      do 60 i=1,npx
         pre=randmlc(iseed)*npxpro+1.0
         j=int(pre)
         ncol=pt_mark(j)
         do 65 k=j,npxpro-1
            pt_mark(k)=pt_mark(k+1)
 65      continue
         pt_mark(npxpro)=0
         npxpro=npxpro-1
         colmat(i)=ncol
 60   continue
c
c     The (x,y) surfaces from 1 to npz are ordered sequentially, then
c     saved in pt_mark(1:npz). After that, their order is randomized.
c
      do 70 i=1,npz
         pt_mark(i)=i
 70   continue
c
      npzpro=npz
      do 75 i=1,npz
         pre=randmlc(iseed)*npzpro+1.0
         j=int(pre)
         nxy=pt_mark(j)
         do 80 k=j,npzpro-1
            pt_mark(k)=pt_mark(k+1)
 80      continue
         pt_mark(npzpro)=0
         npzpro=npzpro-1
         xymat(i)=nxy
 75   continue
c
      return
      end
