c
c     The purpose of this procedure is to describe the direction change 
c     routine of a cell in 3 dimensions. The routine is invoked when the
c     persistence counter of a cell is equal to zero (checked in the
c     motion routine) (it accommodates a 7-digit state):
c
      subroutine movdir3d(predir,v,nexdir)
c
      implicit  none
c
      integer*4 i,predir,counter
      integer*4 v(6),indbin(6),nexdir
      integer*8 iseed
      real*8    aw(6),weight(6),cutoff(7),aw7,dice1
      real*8    dice2,sumwei,sumwn,randmlc
c
      common /list10/ aw7
      common /list13/ iseed
c
c     Set aw(i) = 1. Then, set aw(i) equal to zero for all i=predir.
c
c     The following allows for the transition probability of a cell out
c     of the stationary state to all 6 directional states,i.e. p(i|0),
c     to be uniform (=1/6).
c
      if (predir.eq.0) then
         do 10 i=1,6
            aw(i)=1.0
 10      continue
         goto 30
      end if 
c
      do 20 i=1,6
         if (i.eq.predir) then
            aw(i)=0.0
         else
            aw(i)=1.0
         end if
 20   continue
c
 30   continue
c	
c     Randomly, determine the next direction: Start by counting the number
c     of free sites and computing the sum of their weights
c
      counter=0
      sumwei=0.0
      do 70 i=1,6
         if (v(i).eq.0) then
            counter=counter+1
            indbin(counter)=i
            weight(counter)=aw(i)
            sumwei=sumwei+weight(counter)
         end if
 70   continue
      sumwn=1.0-aw7
c
c     Then, use the random number generator function to determine the
c     next direction.
c
      if (counter.eq.0) then
         nexdir=0
      else
         dice1 = randmlc(iseed)
         if (dice1.le.sumwn) then
            if(counter.eq.1.and.indbin(counter).eq.predir)then
               nexdir=0
            else
               dice2 = randmlc(iseed)
               cutoff(1)=0.0
               do 80 i=2,counter
                  cutoff(i)=cutoff(i-1)+weight(i-1)/sumwei
 80            continue
               cutoff(counter+1)=1.0
               do 90 i=1,counter
                  if(dice2.ge.cutoff(i).and.dice2.lt.cutoff(i+1))then
                     nexdir=indbin(i)
                     return
                  end if
 90            continue
            end if
         else
            nexdir=0
         end if
      end if  
c
      return
      end




