"""Keep missing, duplicate, and conflicting MQ records distinct."""

from scripts.mac_reliability_mq import classify_mq


def test_mq_duplicate_and_missing():
    assert classify_mq([]) == ('', 'no_record')
    assert classify_mq(['.']) == ('', 'dot')
    assert classify_mq(['30']) == ('30', 'numeric')
    assert classify_mq(['30', '30']) == ('30', 'numeric_duplicate_identical')
    assert classify_mq(['30', '31']) == ('', 'duplicate_conflict')
    assert classify_mq(['.', '30']) == ('', 'duplicate_conflict')
