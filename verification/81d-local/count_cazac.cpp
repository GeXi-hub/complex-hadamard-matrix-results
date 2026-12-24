// Exact local counts in Z[zeta_6], independent enumeration.
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <set>
using namespace std;
int main(){
 const int R[6][2]={{1,0},{0,1},{-1,1},{-1,0},{0,-1},{1,-1}};
 const int shifts[4][2]={{0,1},{1,0},{1,1},{1,2}};
 int perm[4][9];
 for(int k=0;k<4;k++)for(int x=0;x<9;x++)
   perm[k][x]=3*((x/3+shifts[k][0])%3)+(x%3+shifts[k][1])%3;
 long six=0,three=0; map<int,long> masks;
 for(int v=0;v<1679616;v++){
   int q=v,a[9]={};for(int j=1;j<9;j++){a[j]=q%6;q/=6;}
   bool ok=true;
   for(int k=0;k<4&&ok;k++){int r=0,s=0;
     for(int j=0;j<9;j++){int z=(a[perm[k][j]]-a[j]+6)%6;r+=R[z][0];s+=R[z][1];}
     ok=(r==0&&s==0);
   }
   if(!ok)continue;
   six++;int mask=0;for(int j=0;j<9;j++)mask|=(a[j]%2)<<j;
   if(!mask)three++;
   for(int g=0;g<6;g++)masks[(g%2)?mask^511:mask]++;
 }
 assert(six==2754 && three==162);
 set<int> lines;
 for(int a=0;a<3;a++)for(int b=0;b<3;b++)if(a||b)
  for(int c=0;c<3;c++){int mask=0;for(int x=0;x<9;x++)if((a*(x/3)+b*(x%3))%3==c)mask|=1<<x;lines.insert(mask);}
 assert(lines.size()==12&&masks.size()==26&&masks[0]==486&&masks[511]==486);
 for(int l:lines)assert(masks[l]==648&&masks[l^511]==648);
 cout<<"normalized mu6="<<six<<" total="<<6*six<<"; normalized mu3="<<three<<" total="<<3*three<<"; sign supports="<<masks.size()<<endl;
}
