"""Make every consumer of this package unimportable while its own suite runs.

A package's tests must run where its consumers do not exist -- that is most of what being a
package means. Merely not importing one proves nothing on a development machine where one is
installed: a leak would succeed quietly, in exactly the setting where somebody would go
looking for it.

So the known consumers are blocked outright and the suite runs the way it runs on a lab
member's laptop. ``tests/test_echoworks_firewall.py`` makes the stronger, name-free version
of the same argument statically -- every import must be something ``pyproject.toml`` declares
-- and this is the dynamic half, which catches what arrives transitively.
"""
import sys

#: Packages that consume this one. Named here and nowhere in the package itself: the
#: dependency runs one way, and a library that knows who imports it has the arrow backwards.
CONSUMERS = ("protease_redesign",)


class _Blocked:
    def find_spec(self, name, path=None, target=None):
        if name.split(".")[0] in CONSUMERS:
            raise ImportError(
                f"{name} is deliberately unimportable here: echoworks must run where its "
                f"consumers do not exist. A test that needs one is an integration test and "
                f"belongs in that consumer's repository.")
        return None


sys.meta_path.insert(0, _Blocked())
