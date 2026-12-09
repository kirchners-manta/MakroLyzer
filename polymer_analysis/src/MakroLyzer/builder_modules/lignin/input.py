"""Commented TOML input and editable examples for the automatic lignin builder."""

from pathlib import Path

from MakroLyzer.builder_modules.globalHelpers import read_recipe


EXAMPLE_FILE = Path(__file__).with_name('examples') / 'lignin.toml'


def write_example(path='lignin.toml'):
    """Copy the packaged, commented example without overwriting an existing file."""
    path = Path(path)
    with path.open('x', encoding='utf-8') as handle:
        handle.write(EXAMPLE_FILE.read_text(encoding='utf-8'))
    return path


def read_lignin_input(path):
    """Read TOML settings or an existing JSON recipe into the shared input schema.

    TOML requires request and optionally search/geometry tables. Version/mode
    fields are supplied here so users edit scientific parameters only. Chemistry
    and numerical validation remain at the existing builder boundary.
    """
    path = Path(path)
    if path.suffix.lower() != '.toml':
        return read_recipe(path)
    try:
        import tomllib
    except ModuleNotFoundError:
        try:
            import tomli as tomllib
        except ModuleNotFoundError as error:
            raise ImportError('TOML input requires the MakroLyzer builder extra on Python < 3.11.') from error
    with path.open('rb') as handle:
        data = tomllib.load(handle)
    if set(data) - {'request', 'search', 'geometry'} or not isinstance(data.get('request'), dict):
        raise ValueError('Lignin TOML requires [request] and permits [search] and [geometry].')
    if {'mode', 'schema_version'} & data['request'].keys():
        raise ValueError('TOML request does not need mode or schema_version fields.')
    return {'mode': 'lignin-automatic', 'schema_version': 1,
            'request': {'mode': 'lignin-targets', 'schema_version': 1, **data['request']},
            'search': data.get('search', {}), 'geometry': data.get('geometry', {})}
