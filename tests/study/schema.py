## @file schema.py
# @brief Validate independent fixture documents against the published draft 2020-12 schema.
# @author Watson
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from jsonschema import Draft202012Validator
import yaml

from fixtures.build_cases import write_fixture


## @brief Exercise each complete public case and invalidate its static source contract.
def main():
    path = Path(__file__).resolve().parents[2] / 'schemas' / 'study-v1.schema.json'
    schema = json.loads(path.read_text(encoding='utf-8'))
    Draft202012Validator.check_schema(schema)
    validator = Draft202012Validator(schema)
    with TemporaryDirectory() as directory:
        root = Path(directory)
        write_fixture(root)
        for name in ('plane', 'transfer', 'partial', 'post', 'stress', 'replay'):
            data = yaml.safe_load((root / (name + '.yaml')).read_text(encoding='utf-8'))
            validator.validate(data)
            for extra in ({'source': 'not_supported'}, {'extra': True}, {'methods': []}):
                if validator.is_valid({**data, **extra}):
                    raise ValueError((name, extra))
            if name == 'post' and validator.is_valid({**data, 'mode': 'pre_execution'}):
                raise ValueError('planning cannot certify a reconstruction')
            if name == 'stress' and validator.is_valid({**data, 'mode': 'post_execution'}):
                raise ValueError('post-execution needs measured evidence')
            if name != 'plane':
                data['methods'][0]['quantity'] = 'plane_pc'
                if validator.is_valid(data):
                    raise ValueError('invalid full-window quantity accepted')
            print(name, 'schema and negative controls passed')


if __name__ == '__main__':
    main()
