"""A stand-in for the requests package that fails every call, as if the server had no network."""


class RequestException(Exception):
    pass


class ConnectionError(RequestException):
    pass


class Timeout(RequestException):
    pass


class exceptions:
    RequestException = RequestException
    ConnectionError = ConnectionError
    Timeout = Timeout


def get(*args, **kwargs):
    raise ConnectionError("no network in tests")


post = get


class Session:
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def get(self, *args, **kwargs):
        raise ConnectionError("no network in tests")
