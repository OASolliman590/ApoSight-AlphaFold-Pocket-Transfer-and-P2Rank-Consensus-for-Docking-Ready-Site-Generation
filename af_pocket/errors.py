class RefusalError(Exception):
    """
    Exception raised when the tool refuses to emit a prediction,
    e.g. because of low TM-score or insufficient pocket overlap.
    """
    def __init__(self, message: str, reason: str):
        super().__init__(message)
        self.reason = reason
