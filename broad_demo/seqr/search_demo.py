import requests,json
s=requests.Session(); s.trust_env=False; B='http://127.0.0.1:8000'
r=s.get(B+'/login'); r=s.post(B+'/api/login',json={'email':'test_superuser@test.com','password':'demo-local-only'},headers={'X-CSRFToken':s.cookies.get('csrf_token','')}); print('login',r.status_code,r.text[:100])
H={'X-CSRFToken':s.cookies.get('csrf_token','')}
r=s.post(B+'/api/users/update_policies',json={'acceptedPolicies':True},headers=H); print('policies',r.status_code)
r=s.get(B+'/api/dashboard'); print('dashboard',r.status_code,{k:v['name'] for k,v in r.json().get('projectsByGuid',{}).items()})
for name,search in [('any inheritance',{'inheritance':{'mode':None}}),('de novo',{'inheritance':{'mode':'de_novo'}}),('recessive',{'inheritance':{'mode':'recessive'}})]:
    h=abs(hash(name))%10**8
    r=s.post(f'{B}/api/search/{h}?sort=xpos',json={'projectFamilies':[{'projectGuid':'R0001_1kg','familyGuids':['F000002_2']}],'search':{**search,'freqs':{'callset':{'ac':1000}}}},headers=H)
    j=r.json(); print(name,r.status_code,j.get('error') or j.get('search',{}).get('totalResults'))
    for v in j.get('searchedVariantIds',[])[:8]: print('   ',v)
    if name=='recessive' or r.status_code!=200: pass
