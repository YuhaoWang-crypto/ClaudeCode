import re,time
from django.core.management import call_command
from django.db import connections
from django.contrib.auth.models import User
src=open('clickhouse_search/all_search_tests.py').read()
imports=src[:src.index('\nclass ')]
ns={}; exec(imports,ns)                                # same models the official test uses
fx=['users','social_auth','1kg_project','variant_searches','reference_data','clickhouse_discovery_variants','clickhouse_search','clickhouse_transcripts']
for db in ['default','reference_data','clickhouse_write']:
    call_command('loaddata',*fx,database=db,verbosity=1)
body=src[src.index('def setUpTestData'):]; body=body[body.index('\n')+1:body.index('super().setUpTestData')]
import textwrap; exec(textwrap.dedent(body),ns)
u=User.objects.get(username='test_superuser'); u.set_password('demo-local-only'); u.save(); print('user',u.email)
