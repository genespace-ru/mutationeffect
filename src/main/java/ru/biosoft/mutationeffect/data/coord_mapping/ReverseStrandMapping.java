package ru.biosoft.mutationeffect.data.coord_mapping;

import ru.biosoft.mutationeffect.data.Interval;

//Given a mapping from S to S' return mapping from RevComp(S) to RevComp(S')
public class ReverseStrandMapping implements CoordinateMapping
{
    private final CoordinateMapping source;
    private Interval inputSequenceBounds, outputSequenceBounds;
    public ReverseStrandMapping(CoordinateMapping source, Interval inputSequenceBounds, Interval outputSequenceBounds)
    {
        this.source = source;
        this.inputSequenceBounds = inputSequenceBounds;
        this.outputSequenceBounds = outputSequenceBounds;
    }
    
    public ReverseStrandMapping(CoordinateMapping source)
    {
    	this(source, source.getInputBounds(), source.getOutputBounds());
    }

    @Override
    public int get(int x)
    {
        int result = source.get( inputSequenceBounds.from + inputSequenceBounds.to - x );
        if( result == -1 )
            return -1;
        return outputSequenceBounds.from + outputSequenceBounds.to - result;
    }

    @Override
    public Interval getInputBounds()
    {
    	int d = inputSequenceBounds.from + inputSequenceBounds.to;
        return new Interval(d - source.getInputBounds().to, d - source.getInputBounds().from);
    }
    
    @Override
    public Interval getOutputBounds() {
    	int d = outputSequenceBounds.from + outputSequenceBounds.to;
        return new Interval(d - source.getOutputBounds().to, d - source.getOutputBounds().from);
    }
}