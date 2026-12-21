c
c     function Power_mod():
c
      INTEGER*8 FUNCTION POWER_MOD(A,J,M)
c
c      include 'mpif.h'
c
      IMPLICIT NONE
c
      INTEGER*8 A, M, B, C
      INTEGER   I, J, N
c    
c     initialization:
c
      N = J
      C = A
      B = 1
c
c     The algorithm to compute A to the Jth power modulus M:
c
      DO WHILE (N .GT. 0)
         I = MOD(N, 2)
         N = INT(N/2)
         IF (I .EQ. 1 .AND. B .EQ. 1) THEN         
            B = MOD(C, M)                              
         ELSEIF (I .EQ. 1 .AND. B .NE. 1) THEN
            B =  MOD(B * C, M)
         END IF
         IF (N .EQ. 0) EXIT
         C = MOD(C * C, M)	                 
      END DO
c
c     save the result:
c
      POWER_MOD = B
c
c     return to calling program:
c
      RETURN
      END 
