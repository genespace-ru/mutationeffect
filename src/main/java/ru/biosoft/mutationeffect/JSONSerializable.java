package ru.biosoft.mutationeffect;

import javax.json.JsonValue;

public interface JSONSerializable {

	default JsonValue toJSON() { throw new UnsupportedOperationException(); }
	default void fromJSON(JsonValue json) { throw new UnsupportedOperationException(); };
}
